"""Find transcript-specific frameshifts and premature stop codons."""

from dataclasses import dataclass, field
from functools import lru_cache
from itertools import product
from pathlib import Path
import gzip
import re
from typing import Protocol
from urllib.parse import unquote


class Reference(Protocol):
    def fetch(self, reference: str, start: int, end: int, /) -> str: ...


@dataclass(frozen=True)
class Candidate:
    """A localized event. REF and ALT use the forward genomic strand."""

    id: str
    chrom: str
    start: int
    ref: str
    alt: str | None
    kind: str
    transcript: str
    strand: str = "+"
    metadata: dict = field(default_factory=dict)


@dataclass(frozen=True)
class _Feature:
    chrom: str
    start: int
    end: int
    strand: str
    phase: str
    attrs: dict[str, str]
    line: int


_STANDARD_TABLE = dict(zip(
    ("".join(codon) for codon in product("TCAG", repeat=3)),
    "FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
))
_COMPLEMENT = str.maketrans("ACGTRYSWKMBDHVNacgtryswkmbdhvn", "TGCAYRSWMKVHDBNtgcayrswmkvhdbn")
_PROTEIN_CIGAR = re.compile(r"([1-9][0-9]*)([MIDFGNUV])")
_CS_TOKEN = re.compile(r":[0-9]+|\*[acgtn]+[A-Z*]|\+[A-Z*]+|-[acgtn]+|~[acgtn]{2}[0-9]+[acgtn]{2}")
_FRAMESHIFT_FEATURES = {"frameshift", "frameshift_variant", "SO:0001589"}


def reverse_complement(sequence: str) -> str:
    return sequence.translate(_COMPLEMENT)[::-1]


@lru_cache(maxsize=None)
def _codon_table(table: int) -> dict[str, str]:
    if table == 1:
        return _STANDARD_TABLE
    try:
        from Bio.Data.CodonTable import unambiguous_dna_by_id
    except ImportError as error:
        raise ValueError(f"NCBI translation table {table} requires Biopython") from error
    try:
        code = unambiguous_dna_by_id[table]
    except KeyError as error:
        raise ValueError(f"Unknown NCBI translation table {table}") from error
    # A context-dependent stop is not a safe PTC call from a codon alone.
    lookup = dict(code.forward_table)
    for codon in code.stop_codons:
        lookup[codon] = "?" if codon in lookup else "*"
    return lookup


def translate_codon(codon: str, table: int = 1) -> str | None:
    amino_acid = _codon_table(table).get(codon.upper())
    return None if amino_acid == "?" else amino_acid


def _parse_attributes(raw: str) -> dict[str, str]:
    return dict(element.split("=", 1) for element in raw.split(";") if "=" in element)


def _parents(feature: _Feature) -> list[str]:
    return [unquote(parent) for parent in feature.attrs.get("Parent", "").split(",") if parent]


def _unknown(feature: _Feature, transcript: str, kind: str, reason: str, **details) -> dict:
    return {
        "chrom": feature.chrom, "start": feature.start, "end": feature.end,
        "strand": feature.strand, "transcript": transcript, "kind": kind,
        "source_line": feature.line, "reason": reason, **details,
    }


def _candidate(feature: _Feature, transcript: str, kind: str, start: int, ref: str,
               alt: str | None, table: int, **details) -> Candidate:
    candidate_id = f"{feature.chrom}:{start + 1}:{kind}:{transcript}"
    metadata = {"translation_table": table, "source_line": feature.line, **details}
    return Candidate(candidate_id, feature.chrom, start, ref, alt, kind,
                     transcript, feature.strand, metadata)


def _fetch(fasta: Reference, chrom: str, start: int, end: int) -> str:
    try:
        sequence = fasta.fetch(chrom, start, end).upper()
    except (KeyError, ValueError, IndexError) as error:
        raise ValueError(f"FASTA interval unavailable: {chrom}:{start}-{end}") from error
    if len(sequence) != end - start:
        raise ValueError(f"FASTA interval truncated: {chrom}:{start}-{end}")
    return sequence


def _ptc(feature: _Feature, transcript: str, table: int, codon: str, positions: list[int],
         candidates: list[Candidate], unlocalized: list[dict], **details) -> None:
    start = min(positions)
    extra = {"codon_positions": positions, "coding_codon": codon, **details}
    if max(positions) - start != 2:
        unlocalized.append(_unknown(feature, transcript, "ptc", "splice_junction_codon",
                                    start=start, end=max(positions) + 1, **extra))
        return
    ref = codon if feature.strand == "+" else reverse_complement(codon)
    candidates.append(_candidate(feature, transcript, "ptc", start, ref, None, table, **extra))


def _transcript_table(transcript: _Feature, cds: list[_Feature], default: int) -> int:
    declared = {
        unquote(feature.attrs[key])
        for feature in [transcript, *cds]
        for key in ("transl_table", "translation_table") if key in feature.attrs
    }
    if len(declared) > 1:
        raise ValueError("Conflicting translation tables")
    number = int(next(iter(declared))) if declared else default
    _codon_table(number)
    return number


def _scan_cds(fasta: Reference, transcript: str, segments: list[_Feature],
              terminal_stops: list[_Feature], table: int, candidates: list[Candidate],
              unlocalized: list[dict]) -> None:
    if not segments:
        return
    feature = segments[0]
    strand = feature.strand
    order = sorted(segments, key=lambda segment: segment.start, reverse=strand == "-")
    cds = []
    positions = []
    previous = None
    for segment in order:
        overlap = previous is not None and (
            segment.start < previous.end if strand == "+" else segment.end > previous.start
        )
        if strand not in {"+", "-"} or segment.chrom != feature.chrom or segment.strand != strand or overlap:
            unlocalized.append(_unknown(segment, transcript, "unknown", "inconsistent_cds_geometry"))
            return
        expected_phase = (-len(positions)) % 3
        if segment.phase not in {"0", "1", "2"} or (previous is not None and int(segment.phase) != expected_phase):
            unlocalized.append(_unknown(segment, transcript, "frameshift", "phase_does_not_localize_event"))
            return
        forward = _fetch(fasta, segment.chrom, segment.start, segment.end)
        if strand == "+":
            seq = forward
            coords = range(segment.start, segment.end)
        else:
            seq = reverse_complement(forward)
            coords = range(segment.end - 1, segment.start - 1, -1)
        # The later phase bases complete the codon started in the preceding CDS.
        leading_partial = int(segment.phase) if previous is None else 0
        if leading_partial > len(seq):
            unlocalized.append(_unknown(segment, transcript, "unknown", "first_cds_shorter_than_phase"))
            return
        cds.append(seq[leading_partial:])
        positions.extend(coords[leading_partial:])
        previous = segment

    coding = "".join(cds)
    if len(coding) % 3:
        unlocalized.append(_unknown(feature, transcript, "frameshift", "cds_length_does_not_localize_event"))
    complete_end = len(coding) - len(coding) % 3
    terminal_positions = {
        coordinate
        for stop in terminal_stops if stop.chrom == feature.chrom and stop.strand == strand
        for coordinate in range(stop.start, stop.end)
    }
    if len(terminal_positions) == 3 and positions and len(coding) % 3 == 0:
        downstream_terminal = (
            max(terminal_positions) < positions[-1] if strand == "-"
            else min(terminal_positions) > positions[-1]
        )
        if downstream_terminal:
            terminal_bases = "".join(_fetch(fasta, feature.chrom, pos, pos + 1)
                                     for pos in sorted(terminal_positions))
            if strand == "-":
                terminal_bases = reverse_complement(terminal_bases)
            downstream_terminal = translate_codon(terminal_bases, table) == "*"
    else:
        downstream_terminal = False
    scan_end = complete_end if downstream_terminal else max(0, complete_end - 3)
    for offset in range(0, scan_end, 3):
        codon = coding[offset:offset + 3]
        if translate_codon(codon, table) == "*":
            _ptc(feature, transcript, table, codon, positions[offset:offset + 3],
                 candidates, unlocalized, source="gff3_cds", codon_index=offset // 3 + 1)


def _cs_substitutions(text: str, span: int) -> dict[int, tuple[str, str]]:
    if not text:
        return {}
    offset = 0
    cursor = 0
    substitutions = {}
    for match in _CS_TOKEN.finditer(text):
        if match.start() != cursor:
            return {}
        cursor = match.end()
        operator, payload = match[0][0], match[0][1:]
        if operator == ":":
            offset += 3 * int(payload)
        elif operator == "*":
            substitutions[offset] = (payload[:-1].upper(), payload[-1])
            offset += len(payload) - 1
        elif operator == "-":
            offset += len(payload)
        elif operator == "~":
            offset += int(payload[2:-2])
    return substitutions if cursor == len(text) and offset == span else {}


def _scan_projection(fasta: Reference, row: _Feature, transcript: str, fields: list[str],
                     table: int, candidates: list[Candidate], unlocalized: list[dict]) -> None:
    if len(fields) < 12:
        raise ValueError("Malformed miniprot PAF row")
    query = unquote(fields[0])
    query_length, query_start, query_end = map(int, fields[1:4])
    strand, chrom = fields[4:6]
    start, end = map(int, fields[7:9])
    if (chrom, strand) != (row.chrom, row.strand) or not (row.start <= start < end <= row.end):
        raise ValueError("PAF interval differs from its miniprot mRNA row")
    target = unquote(row.attrs.get("Target", "")).split()
    if target and target != [query, str(query_start + 1), str(query_end)]:
        raise ValueError("PAF query differs from its miniprot mRNA Target")
    if not 0 <= query_start < query_end <= query_length:
        raise ValueError("Invalid miniprot PAF protein interval")
    tags = {tag[:2]: tag[5:] for tag in fields[12:] if len(tag) >= 5 and tag[2] == tag[4] == ":"}
    cigar = tags.get("cg", "")
    operations = [(int(length), op) for length, op in _PROTEIN_CIGAR.findall(cigar)]
    if not operations or "".join(f"{length}{op}" for length, op in operations) != cigar:
        raise ValueError("Absent or invalid miniprot protein CIGAR")
    span = end - start
    substitutions = _cs_substitutions(tags.get("cs", ""), span)
    nucleotide_span = sum(length * (3 if op in {"M", "D"} else 1)
                          for length, op in operations if op != "I")
    protein_span = sum(length if op in {"M", "I"} else 1 for length, op in operations
                       if op in {"M", "I", "G", "U", "V"})
    if nucleotide_span != span or protein_span != query_end - query_start:
        raise ValueError("Miniprot protein CIGAR disagrees with alignment spans")

    def coordinates(offset: int, length: int) -> range:
        if strand == "+":
            return range(start + offset, start + offset + length)
        return range(end - offset - 1, end - offset - length - 1, -1)

    def bases(offset: int, length: int) -> str:
        coords = coordinates(offset, length)
        forward = _fetch(fasta, chrom, min(coords), max(coords) + 1)
        return forward if strand == "+" else reverse_complement(forward)

    def emit_stop(codon: str, offsets: list[int], query_position: int) -> None:
        if translate_codon(codon, table) != "*":
            return
        positions = [coordinates(position, 1)[0] for position in offsets]
        changed = substitutions.get(offsets[0])
        expected = changed[1] if changed and codon.startswith(changed[0]) else None
        if query_position >= query_end - 1 or expected == "*":
            return
        _ptc(row, transcript, table, codon, positions, candidates, unlocalized,
             source="miniprot_paf", protein=query, protein_position=query_position + 1,
             expected_amino_acid=expected, preceding_projection_frame_offset=frame_offset)

    offset = 0
    query_position = query_start
    frame_offset = 0
    for length, op in operations:
        if op in {"M", "D"}:
            sequence = bases(offset, length * 3)
            for index in range(length):
                codon_offset = offset + index * 3
                emit_stop(sequence[index * 3:index * 3 + 3], list(range(codon_offset, codon_offset + 3)),
                          query_position + index if op == "M" else query_position - 1)
            offset += length * 3
            if op == "M":
                query_position += length
        elif op == "I":
            query_position += length
        elif op in {"N", "U", "V"}:
            if op != "N":
                left = 1 if op == "U" else 2
                right = 3 - left
                if length <= 3:
                    raise ValueError("Miniprot split-codon CIGAR lacks an intron")
                right_offset = offset + length - right
                codon = bases(offset, left) + bases(right_offset, right)
                slots = [*range(offset, offset + left), *range(right_offset, right_offset + right)]
                emit_stop(codon, slots, query_position)
                query_position += 1
            offset += length
        else:  # F leaves extra genomic bases; G consumes a short genomic codon.
            if length not in {1, 2}:
                unlocalized.append(_unknown(row, transcript, "frameshift", "unsupported_frameshift_length",
                                            protein_cigar_op=op, aligned_length=length))
            else:
                genomic_start = min(coordinates(offset, length))
                ref = _fetch(fasta, chrom, genomic_start, genomic_start + length)
                coding_fragment = ref if strand == "+" else reverse_complement(ref)
                extra = {}
                if op == "G":
                    changed = substitutions.get(offset)
                    expected = None
                    if changed and changed[0] == coding_fragment and changed[1] in "ACDEFGHIKLMNPQRSTVWY":
                        expected = changed[1]
                    extra = {
                        "coding_fragment": coding_fragment,
                        "missing_base_count": 3 - length,
                        "insertion_breakpoints": list(range(genomic_start, genomic_start + length + 1)),
                        "expected_amino_acid": expected,
                    }
                candidates.append(_candidate(row, transcript, "frameshift", genomic_start, ref,
                                             "" if op == "F" else None, table, source="miniprot_paf",
                                             protein=query, protein_position=query_position + 1,
                                             protein_cigar_op=op, **extra))
            offset += length
            frame_offset = (frame_offset + length) % 3
            if op == "G":
                query_position += 1


def scan_candidates(gff_path: str | Path, fasta: Reference, translation_table: int = 1) -> tuple[list[Candidate], list[dict]]:
    """Scan annotation and return both localized candidates and explicit unresolved records."""
    _codon_table(translation_table)
    transcripts: dict[str, _Feature] = {}
    cds: dict[str, list[_Feature]] = {}
    stops: dict[str, list[_Feature]] = {}
    projections: dict[str, list[str]] = {}
    miniprot_transcripts = set()
    explicit_frameshifts = []
    candidates: list[Candidate] = []
    unlocalized: list[dict] = []
    paf = None
    opener = gzip.open if str(gff_path).endswith(".gz") else open
    with opener(gff_path, "rt", encoding="utf-8-sig") as stream:
        for line_number, line in enumerate(stream, 1):
            line = line.rstrip("\r\n")
            if line == "##FASTA":
                break
            if line.startswith("##PAF\t"):
                paf = line.split("\t")[1:]
                continue
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            if len(parts) != 9:
                raise ValueError(f"Expected nine GFF3 fields on line {line_number}")
            chrom, source, kind, start_text, end_text, _, strand, phase, raw_attrs = parts
            start, end = int(start_text) - 1, int(end_text)
            if not 0 <= start < end:
                raise ValueError(f"Invalid GFF3 interval on line {line_number}")
            attrs = _parse_attributes(raw_attrs)
            feature = _Feature(unquote(chrom), start, end, strand, phase, attrs, line_number)
            if kind in {"mRNA", "transcript"} and "ID" in attrs:
                transcript = unquote(attrs["ID"])
                if transcript in transcripts:
                    raise ValueError(f"Duplicate transcript ID {transcript!r} on line {line_number}")
                transcripts[transcript] = feature
                if source.lower() == "miniprot":
                    miniprot_transcripts.add(transcript)
                    if paf is not None:
                        projections[transcript] = paf
            elif kind in {"CDS", "stop_codon"}:
                destination = cds if kind == "CDS" else stops
                parents = _parents(feature)
                for transcript in parents:
                    destination.setdefault(transcript, []).append(feature)
                if not parents and kind == "CDS":
                    unlocalized.append(_unknown(feature, "", "unknown", "cds_missing_parent"))
            elif kind in _FRAMESHIFT_FEATURES:
                explicit_frameshifts.append(feature)
            paf = None

    for transcript in dict.fromkeys([*transcripts, *cds]):
        segments = cds.get(transcript, [])
        feature = transcripts.get(transcript) or segments[0]
        table = _transcript_table(feature, segments, translation_table)
        if any("transl_except" in segment.attrs or "exception" in segment.attrs for segment in [feature, *segments]):
            unlocalized.append(_unknown(feature, transcript, "unknown", "translation_exception_requires_review"))
            continue
        frameshifts = int(feature.attrs.get("Frameshift", "0"))
        ptcs = int(feature.attrs.get("StopCodon", "0"))
        before = len(candidates)
        unresolved_before = len(unlocalized)
        if transcript in projections:
            # Treat malformed projection as unresolved; do not fall back to guessed locations.
            projected: list[Candidate] = []
            projected_unresolved: list[dict] = []
            try:
                _scan_projection(fasta, feature, transcript, projections[transcript], table,
                                 projected, projected_unresolved)
            except ValueError as error:
                unlocalized.append(_unknown(feature, transcript, "unknown", "invalid_miniprot_projection",
                                            detail=str(error)))
            else:
                candidates.extend(projected)
                unlocalized.extend(projected_unresolved)
        elif transcript not in miniprot_transcripts or frameshifts == 0:
            _scan_cds(fasta, transcript, segments, stops.get(transcript, []), table, candidates, unlocalized)
        for kind, count in (("frameshift", frameshifts), ("ptc", ptcs)):
            accounted = sum(item.kind == kind for item in candidates[before:])
            accounted += sum(item["kind"] == kind for item in unlocalized[unresolved_before:])
            if count > accounted:
                unlocalized.append(_unknown(feature, transcript, kind, "event_count_without_exact_location",
                                            count=count - accounted))

    for event in explicit_frameshifts:
        parents = _parents(event) or [unquote(event.attrs.get("ID", ""))]
        for transcript in parents:
            if not transcript or event.end - event.start > 2 or event.strand not in {"+", "-"}:
                unlocalized.append(_unknown(event, transcript, "frameshift", "feature_lacks_exact_allele_geometry"))
                continue
            ref = _fetch(fasta, event.chrom, event.start, event.end)
            table = _transcript_table(transcripts.get(transcript, event), [event], translation_table)
            candidates.append(_candidate(event, transcript, "frameshift", event.start, ref, None, table,
                                         source="gff3_frameshift_feature", assembly_lof_validated=False))

    unique = {}
    for candidate in candidates:
        previous = unique.get(candidate.id)
        if previous is None or (previous.alt is None and candidate.alt is not None):
            unique[candidate.id] = candidate
    ordered = sorted(unique.values(), key=lambda candidate: (candidate.chrom, candidate.start, candidate.id))
    return ordered, unlocalized
