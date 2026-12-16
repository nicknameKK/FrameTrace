"""Observe exact local haplotypes in indexed DNA and transcript alignments."""

from __future__ import annotations

from collections import defaultdict
from dataclasses import asdict, dataclass, field, replace
from itertools import product
from typing import TYPE_CHECKING

from .scan import Candidate, reverse_complement, translate_codon

if TYPE_CHECKING:
    from pysam import AlignmentFile, AlignedSegment, FastaFile


_DNA = frozenset("ACGT")
_SENSE = frozenset("ACDEFGHIKLMNPQRSTVWY")
_OUTCOMES = ("lof", "rescue", "other", "noisy")
_ALIGNED = frozenset((0, 7, 8))  # CIGAR M, =, X
_GAP = frozenset((2, 3))  # CIGAR D and N consume reference bases


@dataclass
class PlatformEvidence:
    """Molecule counts are ordered (forward, reverse), including exact alleles."""

    platform: str
    counts: dict[str, tuple[int, int]] = field(default_factory=lambda: dict.fromkeys(_OUTCOMES, (0, 0)))
    rescue_allele: str | None = None
    allele_counts: dict[str, tuple[int, int]] = field(default_factory=dict)
    rescue_allele_counts: dict[str, tuple[int, int]] = field(default_factory=dict)
    raw_molecules: int = 0
    low_mapq: int = 0
    unknown_mapq: int = 0
    competing: int = 0
    competition_observed: int = 0
    competition_unobservable: int = 0
    competition_sources: dict[str, int] = field(default_factory=dict)
    qualified_non_competing: int = 0
    no_anchor: int = 0
    depth_ratio: float | None = None
    n_gap: bool = False
    homopolymer_length: int = 0
    homopolymer: bool = False
    homopolymer_indel: bool = False
    core_start: int | None = None
    core_end: int | None = None
    original_window: PlatformEvidence | None = None
    window_status: str = "INPUT"
    local_ambiguous: int = 0
    local_ambiguous_by_strand: tuple[int, int] = (0, 0)
    net_length_counts: dict[str, int] = field(default_factory=dict)
    local_haplotype_counts: dict[str, int] = field(default_factory=dict)
    mate_conflict: int = 0
    library_count: int = 0
    splice_skipped: int = 0
    nonunique: int = 0
    # Aggregate-only callers cannot reconstruct these observations. Read-backed
    # windows always have measured counts and mappings, including empty ones.
    non_spanning: int | None = None
    non_spanning_clipped: int | None = None
    anchor_edit_failed: int | None = None
    anchor_residual: int | None = None
    local_ambiguous_clusters: dict[str, tuple[int, int]] | None = None
    local_event_clusters: dict[str, tuple[int, int]] | None = None

    @property
    def spanning(self) -> int | None:
        if self.non_spanning is None:
            return None
        return self.qualified_non_competing - self.non_spanning

    @property
    def called_depth_by_strand(self) -> tuple[int, int]:
        return tuple(sum(self.counts[k][s] for k in ("lof", "rescue", "other")) for s in (0, 1))

    @property
    def called_depth(self) -> int:
        return sum(self.called_depth_by_strand)

    @property
    def raw_anchored_depth(self) -> int:
        return self.called_depth + sum(self.counts["noisy"])

    @property
    def noisy_fraction(self) -> float:
        return sum(self.counts["noisy"]) / self.raw_anchored_depth if self.raw_anchored_depth else 0.0


def evidence_dict(evidence: PlatformEvidence) -> dict:
    """Public, recursively auditable representation, including zero-coverage loci."""
    result = asdict(evidence)
    result.update(raw_anchored_depth=evidence.raw_anchored_depth,
                  called_depth=evidence.called_depth, called_depth_by_strand=evidence.called_depth_by_strand,
                  noisy_fraction=evidence.noisy_fraction, spanning=evidence.spanning)
    if evidence.original_window is not None:
        result["original_window"] = evidence_dict(evidence.original_window)
    if evidence.platform == "illumina_rnaseq":
        result["expression"] = {
            "spanning_fragments": evidence.raw_molecules,
            "called_fragments": evidence.called_depth,
            "nmd_or_ase": "COMPATIBLE_NOT_DIAGNOSTIC",
        }
    return result


@dataclass(frozen=True)
class _Region:
    start: int
    end: int
    reference: str
    alternative: str | None
    homopolymer_length: int
    homopolymer_indel: bool
    inferred_g_rescues: dict[str, int] = field(default_factory=dict)


def _minimal_edit(start: int, ref: str, alt: str) -> tuple[int, str, str]:
    # Suffix-first trimming preserves the leftmost representation in a repeat.
    ref_end, alt_end = len(ref), len(alt)
    while ref_end and alt_end and ref[ref_end - 1] == alt[alt_end - 1]:
        ref_end -= 1
        alt_end -= 1
    prefix = 0
    while prefix < min(ref_end, alt_end) and ref[prefix] == alt[prefix]:
        prefix += 1
    return start + prefix, ref[prefix:ref_end], alt[prefix:alt_end]


def _matching_bases(fasta: FastaFile, chrom: str, boundary: int, motif: str, left: bool) -> int:
    """Measure how many bases adjacent to a boundary can shift an indel."""
    matched = 0
    chrom_length = fasta.get_reference_length(chrom)
    cursor = boundary
    limit = 0 if left else chrom_length
    while cursor != limit:
        if left:
            block_start = max(0, cursor - 128)
            chunk = fasta.fetch(chrom, block_start, cursor)[::-1].upper()
            cursor = block_start
        else:
            block_end = min(chrom_length, cursor + 128)
            chunk = fasta.fetch(chrom, cursor, block_end).upper()
            cursor = block_end
        for base in chunk:
            index = -matched - 1 if left else matched
            if base != motif[index % len(motif)]:
                return matched
            matched += 1
    return matched


def _changed_homopolymer(fasta: FastaFile, chrom: str, start: int, ref: str, alt: str) -> int:
    """Count runs that contain a substituted base in either exact allele."""
    if len(ref) != len(alt):
        return 0
    longest = 0
    for offset, (original, replacement) in enumerate(zip(ref, alt)):
        if original == replacement:
            continue
        for allele in (ref, alt):
            base = allele[offset]
            if base not in _DNA:
                continue
            left, right = offset, offset + 1
            while left > 0 and allele[left - 1] == base:
                left -= 1
            while right < len(allele) and allele[right] == base:
                right += 1
            left_extra = _matching_bases(fasta, chrom, start, base, left=True) if left == 0 else 0
            right_extra = (_matching_bases(fasta, chrom, start + len(allele), base, left=False)
                           if right == len(allele) else 0)
            longest = max(longest, right - left + left_extra + right_extra)
    return longest


def _g_repairs(candidate: Candidate, fasta: FastaFile, start: int, ref: str) -> _Region | None:
    """Expand the G fragment to cover all equivalents of allowed codon repairs."""
    missing = candidate.metadata.get("missing_base_count")
    expected = candidate.metadata.get("expected_amino_acid")
    if (candidate.metadata.get("protein_cigar_op") != "G" or expected not in _SENSE
            or not ref or set(ref) - _DNA or missing not in (1, 2) or len(ref) + missing != 3):
        return None
    fragment = ref if candidate.strand == "+" else reverse_complement(ref)
    if candidate.metadata.get("coding_fragment") != fragment:
        return None
    points = candidate.metadata.get("insertion_breakpoints") or ()
    valid_points = sorted({point for point in points if isinstance(point, int) and start <= point <= start + len(ref)})
    core_start, core_end = start, start + len(ref)
    edits = []
    for point in valid_points:
        offset = point - start
        for bases in product("ACGT", repeat=missing):
            inserted = "".join(bases)
            codon = ref[:offset] + inserted + ref[offset:]
            if _translate_candidate_codon(candidate, codon) != expected:
                continue
            left = _matching_bases(fasta, candidate.chrom, point, inserted, left=True)
            right = _matching_bases(fasta, candidate.chrom, point, inserted, left=False)
            core_start, core_end = min(core_start, point - left), max(core_end, point + right)
            hp_length = left + missing + right if len(set(inserted)) == 1 else 0
            edits.append((point, inserted, hp_length))
    if not edits:
        return None
    sequence = fasta.fetch(candidate.chrom, core_start, core_end).upper()
    haplotypes: dict[str, int] = {}
    for point, inserted, hp_length in edits:
        offset = point - core_start
        haplotype = sequence[:offset] + inserted + sequence[offset:]
        haplotypes[haplotype] = max(haplotypes.get(haplotype, 0), hp_length)
    return _Region(core_start, core_end, sequence, None, 0, False, haplotypes)


def _candidate_region(candidate: Candidate, fasta: FastaFile, homopolymer_min_length: int) -> _Region:
    chrom = candidate.chrom
    start, ref, alt = candidate.start, candidate.ref.upper(), candidate.alt
    end = start + len(ref)
    if start < 0 or end > fasta.get_reference_length(chrom):
        raise ValueError(f"Candidate {candidate.id} lies outside reference {chrom}")
    if ref != fasta.fetch(chrom, start, end).upper():
        raise ValueError(f"Candidate {candidate.id} REF does not match the assembly FASTA")
    if candidate.kind == "frameshift" and alt is None:
        inferred_region = _g_repairs(candidate, fasta, start, ref)
        if inferred_region is not None:
            return inferred_region
    if alt is not None:
        alt = alt.upper()
        if candidate.kind != "ptc":
            start, ref, alt = _minimal_edit(start, ref, alt)
    end = start + len(ref)
    motif = ref or alt
    pure_indel = (candidate.kind != "ptc" and alt is not None and bool(ref) != bool(alt)
                  and set(motif) <= _DNA)
    if pure_indel:
        core_start = start - _matching_bases(fasta, chrom, start, motif, left=True)
        core_end = end + _matching_bases(fasta, chrom, end, motif, left=False)
    else:
        core_start, core_end = start, end
    sequence = fasta.fetch(chrom, core_start, core_end).upper()
    rescue = None if alt is None else sequence[:start - core_start] + alt + sequence[end - core_start:]
    hp_length = 0
    if pure_indel and len(set(motif)) == 1:
        hp_length = max(len(sequence), len(rescue))
    elif rescue is not None and candidate.kind != "ptc":
        hp_length = _changed_homopolymer(fasta, chrom, core_start, sequence, rescue)
    hp_indel = pure_indel and hp_length >= homopolymer_min_length
    return _Region(core_start, core_end, sequence, rescue, hp_length, hp_indel)


def _poor_quality(qualities, first: int, last: int, minimum: int) -> bool:
    if minimum == 0:
        return False
    return qualities is None or last > len(qualities) or min(qualities[first:last]) < minimum


@dataclass
class _LocalWindow:
    """CIGAR path and query haplotype within the same fixed pair of anchors."""
    net: int = 0
    left_query_bases: int = 0
    sequence: list[str] = field(default_factory=list)
    near_gap: bool = False
    indels: int = 0
    anchor_edit_failed: bool = False
    # Only complete, purely flanking indels are eligible for event grouping.
    flank_indels: list[tuple[int, str, str]] = field(default_factory=list)


def _flank_signatures(trace: _LocalWindow, region: _Region, reference: str,
                      window_start: int) -> set[str]:
    """Identify repeat-equivalent indels despite unrelated errors elsewhere.

    Positions are 0-based on the forward reference. Deletions start at a base,
    insertions occur before a base. Shift each event independently and stop at
    the first legal position in its flank. The two core insertion boundaries
    belong to the allele and cannot receive a shifted flanking insertion.
    """
    signatures = set()
    for pos, op, motif in trace.flank_indels:
        if not motif or set(motif) - _DNA:
            continue
        left = pos < region.start
        minimum = (window_start if left else region.end) + int(op == "I")
        while pos > minimum and reference[pos - window_start - 1] == motif[-1]:
            motif = motif[-1] + motif[:-1]
            pos -= 1
        signatures.add(f"{'L' if left else 'R'}:{pos}:{op}:{motif}")
    return signatures


def _clipped_at_short_end(read: AlignedSegment, start: int, end: int) -> bool:
    """Count soft clipping only at a read end that falls inside the window."""
    cigar = read.cigartuples or ()

    def soft(operations):
        return next((op for op, _ in operations if op not in (5, 6)), None) == 4

    return ((read.reference_start > start and soft(cigar)) or
            (read.reference_end < end and soft(reversed(cigar))))


def _project_read(read: AlignedSegment, region: _Region, window_start: int, window_end: int,
                  reference: str, min_base_quality: int, quality_flank_bp: int,
                  max_anchor_edits: int, trace: _LocalWindow | None = None) -> tuple[bool, str | None]:
    """Recover the exact query sequence between CIGAR-spanning flanks."""
    seq = read.query_sequence
    if (not seq or not read.cigartuples or read.reference_end is None
            or len(reference) != window_end - window_start
            or read.reference_start > window_start or read.reference_end < window_end):
        return False, None

    seq = seq.upper()
    quals = read.query_qualities
    ref_pos, query_pos = read.reference_start, 0
    left_edits = right_edits = 0
    quality_start = region.start - quality_flank_bp
    quality_end = region.end + quality_flank_bp
    allele = []
    noisy = False
    for operation, length in read.cigartuples:
        if ref_pos > window_end:
            break
        if length <= 0:
            return False, None
        if operation in _ALIGNED:
            end = ref_pos + length
            for lower, upper, segment in ((window_start, region.start, "left"),
                                           (region.start, region.end, "core"),
                                           (region.end, window_end, "right")):
                first, last = max(ref_pos, lower), min(end, upper)
                if first >= last:
                    continue
                q_first = query_pos + first - ref_pos
                q_last = q_first + last - first
                target = reference[first - window_start:last - window_start]
                observed = seq[q_first:q_last]
                if "=" in observed:
                    observed = "".join(target_base if query_base == "=" else query_base
                                       for query_base, target_base in zip(observed, target))
                if len(observed) != last - first:
                    return False, None
                if trace is not None:
                    trace.sequence.append(observed)
                    if segment == "left":
                        trace.left_query_bases += len(observed)
                check_first, check_last = max(first, quality_start), min(last, quality_end)
                poor_quality = check_first < check_last and _poor_quality(
                    quals, q_first + check_first - first, q_first + check_last - first, min_base_quality)
                if segment == "core":
                    noisy |= poor_quality or bool(set(observed) - _DNA)
                    allele.append(observed)
                elif set(target) - _DNA:
                    return False, None
                else:
                    noisy |= poor_quality
                    edits = sum(query != base for query, base in zip(observed, target))
                    if segment == "left":
                        left_edits += edits
                    else:
                        right_edits += edits
            ref_pos = end
            query_pos += length
        elif operation == 1:  # I
            if query_pos + length > len(seq):
                return False, None
            if trace is not None and window_start < ref_pos < window_end:
                trace.sequence.append(seq[query_pos:query_pos + length])
                trace.net += length
                trace.indels += 1
                if ref_pos < region.start:
                    trace.left_query_bases += length
                trace.near_gap |= (0 < region.start - ref_pos <= 2 or 0 < ref_pos - region.end <= 2)
            if region.start <= ref_pos <= region.end:
                inserted = seq[query_pos:query_pos + length]
                poor_quality = _poor_quality(quals, query_pos, query_pos + length, min_base_quality)
                noisy |= bool(poor_quality or len(inserted) != length or set(inserted) - _DNA)
                allele.append(inserted)
            elif window_start < ref_pos < window_end:
                if trace is not None:
                    trace.flank_indels.append((ref_pos, "I", seq[query_pos:query_pos + length]))
                if ref_pos < region.start:
                    left_edits += length
                else:
                    right_edits += length
                if quality_start < ref_pos < quality_end:
                    noisy |= _poor_quality(quals, query_pos, query_pos + length, min_base_quality)
            query_pos += length
        elif operation in _GAP:
            end = ref_pos + length
            left = max(0, min(end, region.start) - max(ref_pos, window_start))
            right = max(0, min(end, window_end) - max(ref_pos, region.end))
            in_core = max(ref_pos, region.start) < min(end, region.end)
            if operation == 3:  # A splice or reference skip cannot serve as an anchor.
                if left or right:
                    return False, None
                noisy |= in_core
            else:
                if left or right:
                    deleted = reference[max(ref_pos, window_start) - window_start:min(end, window_end) - window_start]
                    if set(deleted) - _DNA:
                        return False, None
                    if trace is not None and (left == length or right == length):
                        trace.flank_indels.append((ref_pos, "D", deleted))
                if trace is not None and ref_pos < window_end and end > window_start:
                    trace.net -= min(end, window_end) - max(ref_pos, window_start)
                    trace.indels += 1
                    trace.near_gap |= (0 <= region.start - end <= 2 or 0 <= ref_pos - region.end <= 2)
                # A single deletion crossing the core boundary is a larger edit.
                if (left or right) and (in_core or (left and right)):
                    noisy = True
                left_edits += left
                right_edits += right
            ref_pos = end
        elif operation == 4:  # S
            query_pos += length
        elif operation not in (5, 6):  # H, P
            return False, None
    # Finish validating the full window before attributing a failure solely
    # to the edit budget. A later splice or invalid flank takes precedence.
    if ref_pos < window_end:
        return False, None
    if max(left_edits, right_edits) > max_anchor_edits:
        if trace is not None:
            trace.anchor_edit_failed = True
        return False, None
    return True, None if noisy else "".join(allele)


def _tag(read: AlignedSegment, name: str) -> int | None:
    value = read.get_tag(name) if read.has_tag(name) else None
    return value if isinstance(value, int) and value >= 0 else None


def _competing(primary: list[AlignedSegment], secondary: list[AlignedSegment],
               score_ratio: float, platform: str = "hifi") -> tuple[bool, set[str]]:
    observed = set()
    competing = False
    for read in primary:
        if platform == "illumina_rnaseq":
            nh = _tag(read, "NH")
            if nh is not None:
                observed.add("NH")
            competing |= nh != 1
            continue
        # Resolve each mate separately. BWA's scored alternative takes
        # precedence over its unscored XA list for that mate only.
        score = _tag(read, "AS")
        xs = _tag(read, "XS") if platform == "illumina_wgs" else None
        if score and xs is not None:
            observed.add("AS_XS")
            competing |= xs >= score * score_ratio
            continue
        sources = set()
        first, second = _tag(read, "s1"), _tag(read, "s2")
        if first and second is not None:
            sources.add("s1_s2")
            competing |= second >= first * score_ratio
        if score:
            for other in secondary:
                if (other.is_read1, other.is_read2) != (read.is_read1, read.is_read2):
                    continue
                alt_score = _tag(other, "AS")
                if alt_score is not None:
                    sources.add("secondary_as")
                    competing |= alt_score >= score * score_ratio
        if platform == "illumina_wgs":
            if (not sources and xs is None and read.has_tag("XA")
                    and str(read.get_tag("XA")).strip(" ;")):
                sources.add("XA")
                competing = True
            if not sources:
                raise ValueError("Illumina WGS must retain competing alignment evidence for each "
                                 "overlapping mate (AS/XS, XA, s1/s2 or a scored secondary)")
        observed.update(sources)
    return competing, observed


def _allele_key(chrom: str, region: _Region, allele: str) -> str:
    if allele == region.reference:
        return "assembly"
    start, ref, alt = _minimal_edit(region.start, region.reference, allele)
    return f"{chrom}:{start}:{ref or '-'}>{alt or '-'}"


def _translate_candidate_codon(candidate: Candidate, allele: str) -> str | None:
    if len(allele) != 3:
        return None
    if candidate.strand == "-":
        allele = reverse_complement(allele)
    table = candidate.metadata.get("translation_table", 1)
    return translate_codon(allele, table)


def _is_rescue(candidate: Candidate, region: _Region, allele: str) -> bool:
    if allele == region.reference:
        return False
    if region.alternative is not None and allele != region.alternative:
        return False
    if candidate.kind != "ptc":
        return region.alternative is not None or allele in region.inferred_g_rescues
    if region.alternative is None and sum(x != y for x, y in zip(region.reference, allele)) != 1:
        return False
    expected = candidate.metadata.get("expected_amino_acid")
    amino_acid = _translate_candidate_codon(candidate, allele)
    return amino_acid not in ("*", None) and (expected in (None, "X", "*") or amino_acid == expected)


def _local_status(c: Candidate, region: _Region, ref: str, anchor: int, allele: str,
                  trace: _LocalWindow) -> tuple[str, bool]:
    """A core-only vote cannot settle a conflicting phased, full-window edit.

    Keep the original vote in the counts so it still contributes to LOF vetoes
    and cross-platform conflicts. Record local ambiguity for the recurrence test.
    """
    query = "".join(trace.sequence)
    if len(query) - len(ref) != trace.net:
        return "INCONSISTENT_CIGAR", True
    if query == ref:
        return "EXACT_REFERENCE", allele != region.reference
    left, right = ref[:anchor], ref[-anchor:]
    if _is_rescue(c, region, allele) and query == left + allele + right:
        return "EXACT_REPAIR", False
    if c.kind != "frameshift":
        return "LINKED_VARIATION", bool(trace.net % 3)
    delta = len(allele) - len(region.reference)
    if (trace.net - delta) % 3:
        return "CORE_NET_FRAME_CONFLICT", True
    if trace.near_gap:
        return "ADJACENT_INDEL", True
    # Repeated flanking sequence can be absorbed into the core after gap
    # translation. A repair plus a whole number of codons is not uniquely
    # attributable to the nominal frameshift (e.g. upstream ATCATC).
    repairs = ([region.alternative] if region.alternative is not None
               else region.inferred_g_rescues)
    for repair in repairs:
        extra = trace.net - (len(repair) - len(region.reference))
        if extra and not extra % 3 and allele not in (region.reference, repair):
            if len(allele) != len(repair) and (trace.indels > 1 or len(set(allele + repair)) > 1):
                return "COMPLEX_IN_FRAME_NEIGHBOR", True
        if query == left + repair + right and allele != repair:
            return "SHIFTED_REPAIR", True
    return "LINKED_VARIATION", False


def _skips_window(read: AlignedSegment, start: int, end: int) -> bool:
    position = read.reference_start
    for operation, length in read.cigartuples or ():
        if position >= end:
            break
        if operation == 3 and position + length > start:
            return True
        if operation in _ALIGNED or operation in _GAP:
            position += length
    return False


def _rna_library(read: AlignedSegment, libraries: dict) -> str:
    if read.has_tag("RG"):
        rg = read.get_tag("RG")
        if libraries and rg not in libraries:
            raise ValueError(f"Undeclared RNA read group {rg}")
        return libraries.get(rg, rg)
    values = set(libraries.values())
    if len(values) > 1:
        raise ValueError("Multi-library RNA-seq requires RG tags on all overlapping records")
    return next(iter(values), "single_bam")


def _unsafe_g_codon(original: Candidate, core: _Region, trace: _LocalWindow) -> str | None:
    """Reject a second, linked stop concealed by the smaller G repair window.

    A repeat-equivalent insertion can shift inside the core without changing
    sequence. The codon begins at the original fragment offset on that repaired
    sequence. Counting observed left query bases also accounts for upstream I/D.
    """
    offset = trace.left_query_bases + original.start - core.start
    query = "".join(trace.sequence)
    if offset < 0 or offset + 3 > len(query):
        return "G_CODON_UNOBSERVED"
    aa = _translate_candidate_codon(original, query[offset:offset + 3])
    if aa == "*":
        return "G_LINKED_STOP"
    if aa is None:
        return "G_CODON_UNOBSERVED"
    return None


def _collect_window(candidate: Candidate, fasta: FastaFile, bam: AlignmentFile, platform: str,
                    config: dict, baseline_depth: float | None,
                    original_g: Candidate | None = None) -> PlatformEvidence:
    common = config.get("evidence", config)
    settings = {**common, **common.get(platform.casefold(), {})}
    anchor = settings.get("anchor_bp", 10)
    max_anchor_edits = settings.get("max_anchor_edits", 2 if platform.casefold() == "ont" else 1)
    quality_flank_bp = settings.get("quality_flank_bp", 2)
    min_mapq = settings.get("min_mapq", 30)
    gap_bp = settings.get("gap_bp", 20)
    min_base_quality = settings.get("min_base_quality", 10)
    hp_min = settings.get("homopolymer_min_length", 5)
    ratio = settings.get("competitor_score_ratio", 0.95)
    if not (0 <= max_anchor_edits < anchor and quality_flank_bp >= 0 and min_base_quality >= 0):
        raise ValueError("Invalid anchor or base-quality settings")
    region = _candidate_region(candidate, fasta, hp_min)
    chrom_length = fasta.get_reference_length(candidate.chrom)
    window_start = region.start - anchor
    window_end = region.end + anchor
    fetch_start, fetch_end = max(0, window_start), min(chrom_length, window_end)
    reference = fasta.fetch(candidate.chrom, fetch_start, fetch_end).upper()
    gap_context = fasta.fetch(candidate.chrom, max(0, region.start - gap_bp),
                              min(chrom_length, region.end + gap_bp)).upper()
    evidence = PlatformEvidence(platform=platform, n_gap="N" in gap_context,
                                homopolymer_length=region.homopolymer_length,
                                homopolymer=region.homopolymer_length >= hp_min,
                                homopolymer_indel=region.homopolymer_indel,
                                core_start=region.start, core_end=region.end)

    rna = platform == "illumina_rnaseq"
    libraries = {}
    if rna:
        header = getattr(bam, "header", {})
        if hasattr(header, "to_dict"):
            header = header.to_dict()
        libraries = {g["ID"]: g.get("LB") or g["ID"] for g in header.get("RG", ())}
    primaries, secondaries = defaultdict(list), defaultdict(list)
    skipped = set()
    for read in bam.fetch(candidate.chrom, fetch_start, fetch_end):
        if read.is_unmapped or read.is_duplicate or read.is_qcfail or read.is_supplementary or not read.query_name:
            continue
        name = (_rna_library(read, libraries), read.query_name) if rna else read.query_name
        if read.is_secondary:
            secondaries[name].append(read)
        elif (read.reference_end is not None and read.reference_start <= candidate.start
              and read.reference_end >= candidate.start + len(candidate.ref)):
            if rna and _skips_window(read, window_start, window_end):
                skipped.add(name)
                continue
            primaries[name].append(read)

    if rna:
        evidence.library_count = len({name[0] for name in primaries})
        evidence.splice_skipped = len(skipped)
    evidence.raw_molecules = len(primaries)
    if baseline_depth is not None and baseline_depth > 0:
        evidence.depth_ratio = evidence.raw_molecules / baseline_depth

    haplotypes: dict[str, list[int]] = defaultdict(lambda: [0, 0])
    blocked: dict[str, list[int]] = defaultdict(lambda: [0, 0])
    exact_clusters: dict[str, list[int]] = defaultdict(lambda: [0, 0])
    event_clusters: dict[str, list[int]] = defaultdict(lambda: [0, 0])
    noisy_counts = [0, 0]
    ambiguous_counts = [0, 0]
    non_spanning = clipped = edit_failed = residual = 0
    in_bounds = window_start >= 0 and window_end <= chrom_length
    for name, reads in primaries.items():
        qualified = [read for read in reads if min_mapq <= read.mapping_quality < 255
                     or (rna and read.mapping_quality == 255 and _tag(read, "NH") == 1)]
        if not qualified:
            evidence.low_mapq += 1
            evidence.unknown_mapq += int(any(read.mapping_quality == 255 for read in reads))
        competing, sources = _competing(reads, secondaries.get(name, []), ratio, platform)
        if rna:
            evidence.nonunique += int(competing)
        evidence.competition_observed += int(bool(sources))
        for source in sorted(sources):
            evidence.competition_sources[source] = evidence.competition_sources.get(source, 0) + 1
        evidence.competing += int(competing)
        if competing or not qualified:
            continue
        evidence.qualified_non_competing += 1

        anchored = []
        partial = []
        spans = budget_failure = False
        if in_bounds:
            for read in qualified:
                spans |= read.reference_start <= window_start and read.reference_end >= window_end
                trace = _LocalWindow()
                has_anchors, allele = _project_read(read, region, window_start, window_end, reference,
                                                   min_base_quality, quality_flank_bp, max_anchor_edits, trace)
                budget_failure |= trace.anchor_edit_failed
                if has_anchors:
                    anchored.append((read, allele, trace))
                elif (platform.startswith("illumina_") and len(qualified) > 1 and
                      read.reference_start < region.start and read.reference_end > region.end):
                    # A shorter mate can contradict a fully anchored allele but
                    # can never make an unanchored fragment count as spanning.
                    ok, mate = _project_read(read, region, region.start, region.end, region.reference,
                                             min_base_quality, 0, 0)
                    if ok:
                        partial.append(mate)
        if not anchored:
            evidence.no_anchor += 1
            # A single qualified mate must span the complete window. Partial
            # mates cannot be stitched together, and a successful mate wins.
            if not in_bounds:
                residual += 1
            elif not spans:
                non_spanning += 1
                clipped += int(any(_clipped_at_short_end(r, window_start, window_end) for r in qualified))
            elif budget_failure:
                edit_failed += 1
            else:
                residual += 1
            continue

        # Use read 1's orientation when both mates contribute to the same molecule.
        strand_read, _, chosen = max(anchored, key=lambda item: (item[0].is_read1, item[0].mapping_quality,
                                                                 not item[0].is_reverse, -item[0].reference_start))
        strand = int(strand_read.is_reverse)
        observed_alleles = {allele for _, allele, _ in anchored} | set(partial)
        conflict = (len(observed_alleles) > 1 or
                    len({"".join(trace.sequence) for _, _, trace in anchored}) > 1)
        evidence.mate_conflict += int(conflict)
        net_key = "mate_conflict" if conflict else str(chosen.net)
        evidence.net_length_counts[net_key] = evidence.net_length_counts.get(net_key, 0) + 1
        if not conflict and None not in observed_alleles:
            allele = observed_alleles.pop()
            status, ambiguous = _local_status(candidate, region, reference, anchor, allele, chosen)
            unsafe = (_unsafe_g_codon(original_g, region, chosen)
                      if original_g is not None and allele == region.alternative else None)
            if unsafe:
                status, ambiguous = unsafe, True
                blocked[unsafe][strand] += 1
            else:
                haplotypes[allele][strand] += 1
            ambiguous_counts[strand] += int(ambiguous)
            if ambiguous:
                exact_clusters["".join(chosen.sequence)][strand] += 1
                # A molecule can carry several distinct signatures. It votes
                # once per signature, even when equivalent gaps recur in cis.
                for key in _flank_signatures(chosen, region, reference, window_start):
                    event_clusters[key][strand] += 1
        else:
            status = "MATE_CONFLICT" if conflict else "NOISY"
            noisy_counts[strand] += 1
        evidence.local_haplotype_counts[status] = evidence.local_haplotype_counts.get(status, 0) + 1

    evidence.local_ambiguous_by_strand = tuple(ambiguous_counts)
    evidence.local_ambiguous = sum(ambiguous_counts)
    evidence.local_ambiguous_clusters = {k: tuple(v) for k, v in sorted(exact_clusters.items())}
    evidence.local_event_clusters = {k: tuple(v) for k, v in sorted(event_clusters.items())}
    evidence.non_spanning = non_spanning
    evidence.non_spanning_clipped = clipped
    evidence.anchor_edit_failed = edit_failed
    evidence.anchor_residual = residual
    evidence.competition_unobservable = evidence.raw_molecules - evidence.competition_observed
    counts = {outcome: [0, 0] for outcome in _OUTCOMES}
    counts["noisy"] = noisy_counts
    for why, support in blocked.items():
        evidence.allele_counts["other:" + why] = tuple(support)
        for i, n in enumerate(support):
            counts["other"][i] += n
    localized = (bool(candidate.ref or candidate.alt) and candidate.metadata.get("localized", True)
                 and candidate.metadata.get("assembly_lof_validated", True))
    if localized and candidate.kind == "ptc":
        localized = _translate_candidate_codon(candidate, region.reference) == "*"
    rescue_haplotypes = set()
    for allele, support in haplotypes.items():
        key = _allele_key(candidate.chrom, region, allele)
        evidence.allele_counts[key] = tuple(support)
        if localized and _is_rescue(candidate, region, allele):
            evidence.rescue_allele_counts[key] = tuple(support)
            rescue_haplotypes.add(allele)
    strongest_rescue = None
    if rescue_haplotypes:
        strongest_support = max(sum(haplotypes[allele]) for allele in rescue_haplotypes)
        tied = [allele for allele in rescue_haplotypes if sum(haplotypes[allele]) == strongest_support]
        if len(tied) == 1:
            strongest_rescue = tied[0]
            evidence.rescue_allele = _allele_key(candidate.chrom, region, strongest_rescue)

    if localized and candidate.kind == "ptc":
        selected_allele = region.alternative if region.alternative is not None else strongest_rescue
        if selected_allele is not None and _is_rescue(candidate, region, selected_allele):
            evidence.homopolymer_length = _changed_homopolymer(
                fasta, candidate.chrom, region.start, region.reference, selected_allele)
            evidence.homopolymer = evidence.homopolymer_length >= hp_min
    elif strongest_rescue in region.inferred_g_rescues:
        evidence.homopolymer_length = region.inferred_g_rescues[strongest_rescue]
        evidence.homopolymer = evidence.homopolymer_length >= hp_min
        evidence.homopolymer_indel = evidence.homopolymer

    for allele, support in haplotypes.items():
        outcome = "other"
        if localized and allele == region.reference:
            outcome = "lof"
        elif localized and allele == strongest_rescue:
            outcome = "rescue"
        counts[outcome][0] += support[0]
        counts[outcome][1] += support[1]
    evidence.counts = {outcome: tuple(support) for outcome, support in counts.items()}
    observed = [sum(v[i] for v in exact_clusters.values()) for i in (0, 1)]
    if (observed != ambiguous_counts or any(n > c for n, c in zip(observed, evidence.called_depth_by_strand))
            or evidence.no_anchor != non_spanning + edit_failed + residual
            or evidence.qualified_non_competing != evidence.raw_anchored_depth + evidence.no_anchor):
        raise ValueError("Inconsistent molecule accounting within the local window")
    return evidence


def collect_evidence(candidate: Candidate, fasta: FastaFile, bam: AlignmentFile, platform: str,
                     config: dict, baseline_depth: float | None = None) -> PlatformEvidence:
    """Select a unique translation-compatible G repair within this BAM only.

    Repeat equivalents stay inside the reduced core. Both sets of evidence
    reach triage to avoid hiding competing alignments or LOF vetoes.
    """
    platform = platform.casefold()
    original = _collect_window(candidate, fasta, bam, platform, config, baseline_depth)
    if candidate.metadata.get("protein_cigar_op") != "G" or candidate.alt is not None:
        return original
    original.window_status = "NO_UNIQUE_RESCUE"
    if not original.rescue_allele:
        return original
    threshold = config.get("evidence", config).get("homopolymer_min_length", 5)
    region = _candidate_region(candidate, fasta, threshold)
    matches = [a for a in region.inferred_g_rescues
               if _allele_key(candidate.chrom, region, a) == original.rescue_allele]
    if len(matches) != 1:
        return original
    start, ref, alt = _minimal_edit(region.start, region.reference, matches[0])
    if ref or len(alt) != candidate.metadata["missing_base_count"]:
        raise ValueError("Invalid G insertion repair")
    repair = replace(candidate, start=start, ref=ref, alt=alt)
    small = _candidate_region(repair, fasta, threshold)
    a, b = small.start - region.start, small.end - region.start
    if not (0 <= a <= b <= len(region.reference) and small.alternative is not None and
            region.reference[:a] + small.alternative + region.reference[b:] == matches[0]):
        raise ValueError("Non-equivalent G repair")
    if (small.start, small.end) == (region.start, region.end):
        original.window_status = "ALREADY_MINIMAL"
        return original
    original.window_status = "ORIGINAL_G"
    reduced = _collect_window(repair, fasta, bam, platform, config, baseline_depth, original_g=candidate)
    reduced.original_window = original
    reduced.window_status = "MINIMAL_G"
    return reduced
