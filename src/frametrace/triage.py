"""Classify a candidate from separate platform-level molecule counts."""

from dataclasses import asdict, dataclass, field
import math
from typing import TYPE_CHECKING, Any

if TYPE_CHECKING:
    from .evidence import PlatformEvidence


CONFIRMED_TRUE_LOF = "CONFIRMED_TRUE_LOF"
HETEROZYGOUS_LOF = "HETEROZYGOUS_LOF"
ASSEMBLY_POLISHING_ERROR = "ASSEMBLY_POLISHING_ERROR"
PLATFORM_DISCORDANT_UNRESOLVED = "PLATFORM_DISCORDANT_UNRESOLVED"
AMBIGUOUS_PARALOG_OR_MAPPING = "AMBIGUOUS_PARALOG_OR_MAPPING"
INSUFFICIENT_EVIDENCE_UNRESOLVED = "INSUFFICIENT_EVIDENCE_UNRESOLVED"


@dataclass(frozen=True)
class Decision:
    label: str
    reason_code: str
    subtype: str | None = None
    details: dict[str, Any] = field(default_factory=dict)


@dataclass
class _PlatformDecision:
    raw_anchored_depth: int
    raw_anchored_depth_by_strand: tuple[int, int]
    called_depth: int
    called_depth_by_strand: tuple[int, int]
    # Compatibility names for callers that predate the v2 denominator change.
    effective_depth: int
    depth_by_strand: tuple[int, int]
    lof_fraction: float
    rescue_fraction: float
    lof_fraction_by_strand: tuple[float, float]
    rescue_fraction_by_strand: tuple[float, float]
    rescue_allele: str | None
    noisy_fraction: float
    max_noisy_fraction: float
    local_ambiguous: int
    local_ambiguous_by_strand: tuple[int, int]
    local_ambiguous_fraction: float
    local_ambiguous_single_strand_fraction: float
    local_ambiguous_bilateral: bool
    local_ambiguous_extreme: bool
    local_ambiguous_veto: bool
    local_pooled_veto: bool
    local_exact_veto: bool | None
    local_event_veto: bool | None
    local_exact_hits: list[str]
    local_event_hits: list[str]
    local_peak_sequence: str | None
    local_peak_by_strand: tuple[int, int]
    local_peak_fraction: float
    low_mapq_fraction: float | None
    competing_fraction: float | None
    competition_observed: int | None
    depth_ratio: float | None
    qualified_non_competing: int | None
    no_anchor: int | None
    non_spanning: int | None
    non_spanning_clipped: int | None
    anchor_edit_failed: int | None
    anchor_residual: int | None
    spanning: int | None
    raw_anchor_failure_fraction: float | None
    anchor_failure_fraction: float | None
    structural_anchor_failure_fraction: float | None
    mapping_flags: list[str]
    enough_depth: bool
    lof_veto: bool
    other_peak_fraction: float
    rescue_peak_margin: float
    fisher_p: float | None = None
    strand_af_delta: float | None = None
    strand_or_noisy: bool = False
    opinion: str | None = None
    lof_upper: float | None = None
    non_restoration_upper: float | None = None
    minimum_exact_depth: int | None = None


def _ratio(numerator: int, denominator: int) -> float:
    return numerator / denominator if denominator else 0.0


def _log_choose(n: int, k: int) -> float:
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def _fisher_two_sided(lof: tuple[int, int], rescue: tuple[int, int]) -> float:
    """Sum tables with fixed margins and probability at most the observed one."""
    lof_total = sum(lof)
    rescue_total = sum(rescue)
    forward_total = lof[0] + rescue[0]
    start = max(0, forward_total - rescue_total)
    end = min(lof_total, forward_total)

    def log_weight(forward_lof: int) -> float:
        return _log_choose(lof_total, forward_lof) + _log_choose(
            rescue_total, forward_total - forward_lof
        )

    observed = log_weight(lof[0])
    normalizer = _log_choose(lof_total + rescue_total, forward_total)
    weights = (log_weight(forward_lof) for forward_lof in range(start, end + 1))
    probability = math.fsum(
        math.exp(weight - normalizer) for weight in weights if weight <= observed + 1e-10
    )
    return min(probability, 1.0)


def _binomial_cdf(k: int, n: int, p: float, coefficients: list[float]) -> float:
    log_success = math.log(p)
    log_failure = math.log1p(-p)
    return math.fsum(
        math.exp(coefficients[i] + i * log_success + (n - i) * log_failure)
        for i in range(k + 1)
    )


def _exact_upper(k: int, n: int, confidence: float) -> float:
    """One-sided Clopper–Pearson upper bound for k events in n molecules."""
    alpha = 1 - confidence
    if k == 0:
        return -math.expm1(math.log(alpha) / n)
    if k == n:
        return 1.0

    upper_tail = k > n // 2
    tail_k = n - k - 1 if upper_tail else k
    coefficients = [_log_choose(n, i) for i in range(tail_k + 1)]
    lower, upper = k / n, 1.0
    for _ in range(45):
        midpoint = (lower + upper) / 2
        if upper_tail:
            cdf = 1 - _binomial_cdf(tail_k, n, 1 - midpoint, coefficients)
        else:
            cdf = _binomial_cdf(tail_k, n, midpoint, coefficients)
        if cdf > alpha:
            lower = midpoint
        else:
            upper = midpoint
    return upper


def _evidence_flags(evidence, settings):
    low_mapq = None
    competing = None
    flags = []
    if evidence.raw_molecules:
        low_mapq = evidence.low_mapq / evidence.raw_molecules
        competing = evidence.competing / evidence.raw_molecules
        if evidence.raw_molecules >= settings["min_raw_for_mapping"]:
            if low_mapq >= settings["max_low_mapq_fraction"]:
                flags.append("LOW_OR_UNKNOWN_MAPQ")
            if competing >= settings["max_competing_fraction"]:
                flags.append("COMPETING_ALIGNMENT")
    if evidence.depth_ratio is not None and evidence.depth_ratio >= settings["collapse_depth_ratio"]:
        flags.append("ELEVATED_DEPTH")
    return low_mapq, competing, flags


def _recurrence(pair, depth, rules):
    """Use the entire called population for both tests, including one-sided peaks."""
    bilateral = (
        min(pair) >= rules["local_ambiguous_min_per_strand"]
        and sum(pair) >= rules["local_ambiguous_min_total"]
        and _ratio(sum(pair), depth) >= rules["local_ambiguous_min_fraction"]
    )
    extreme = _ratio(max(pair), depth) >= rules["local_ambiguous_single_strand_fraction"]
    return bilateral, extreme


def _local_guards(evidence, ambiguous, depth, rules):
    exact = getattr(evidence, "local_ambiguous_clusters", None)
    events = getattr(evidence, "local_event_clusters", None)
    pooled = _recurrence(ambiguous, depth, rules)
    # An old aggregate record provides no evidence of dispersion.
    if exact is None and events is None:
        return dict(local_pooled_veto=any(pooled), local_ambiguous_veto=any(pooled),
                    local_ambiguous_bilateral=pooled[0], local_ambiguous_extreme=pooled[1],
                    local_exact_veto=None, local_event_veto=None, local_exact_hits=[],
                    local_event_hits=[], local_peak_sequence=None, local_peak_by_strand=(0, 0),
                    local_peak_fraction=0.0)
    if exact is None:
        raise ValueError("Event clusters are missing their exact haplotype counts")
    exact_hits, event_hits = [], []
    bilateral = extreme = False
    # Each molecule contributes once per signature. Distinct events may share
    # molecules, so their counts must never be summed across signatures.
    for groups, hits in ((exact, exact_hits), (events or {}, event_hits)):
        for key, pair in sorted(groups.items()):
            if (len(pair) != 2 or not sum(pair)
                    or any(type(n) is not int or not 0 <= n <= a for n, a in zip(pair, ambiguous))):
                raise ValueError("Inconsistent local cluster counts")
            both, one = _recurrence(pair, depth, rules)
            if both or one:
                hits.append(key)
                bilateral |= both
                extreme |= one
    if any(sum(pair[i] for pair in exact.values()) != ambiguous[i] for i in (0, 1)):
        raise ValueError("Haplotype counts do not conserve ambiguous strands")
    peak = min(exact, key=lambda k: (-sum(exact[k]), k), default=None)
    counts = tuple(exact[peak]) if peak is not None else (0, 0)
    return dict(local_pooled_veto=any(pooled), local_exact_veto=bool(exact_hits),
                local_event_veto=bool(event_hits) if events is not None else None,
                local_ambiguous_veto=bilateral or extreme, local_ambiguous_bilateral=bilateral,
                local_ambiguous_extreme=extreme, local_exact_hits=exact_hits,
                local_event_hits=event_hits, local_peak_sequence=peak,
                local_peak_by_strand=counts, local_peak_fraction=_ratio(sum(counts), depth))


def _anchor_guards(evidence, raw):
    q = getattr(evidence, "qualified_non_competing", None)
    failed = getattr(evidence, "no_anchor", None)
    unspanned = getattr(evidence, "non_spanning", None)
    clipped = getattr(evidence, "non_spanning_clipped", None)
    over = getattr(evidence, "anchor_edit_failed", None)
    other = getattr(evidence, "anchor_residual", None)
    original = failed / q if q and failed is not None else None
    spanning = None
    fraction, structural = original, None
    if any(x is not None for x in (unspanned, clipped, over, other)):
        if (any(type(x) is not int or x < 0 for x in (unspanned, clipped, over, other, q, failed))
                or clipped > unspanned or failed != unspanned + over + other or q != failed + raw):
            raise ValueError("Inconsistent anchor geometry")
        spanning = q - unspanned
        fraction = over / spanning if spanning else None
        # Only ordinary read ends are exempt. Keep a separate safeguard for
        # missing sequence on clipped ends and for anomalous full-window CIGARs.
        denom = spanning + clipped
        structural = (over + other + clipped) / denom if denom else None
    return dict(qualified_non_competing=q, no_anchor=failed, non_spanning=unspanned,
                non_spanning_clipped=clipped, anchor_edit_failed=over, anchor_residual=other,
                spanning=spanning, raw_anchor_failure_fraction=original, anchor_failure_fraction=fraction,
                structural_anchor_failure_fraction=structural)


def _assess_platform(evidence, platform, homopolymer, settings):
    lof = evidence.counts.get("lof", (0, 0))
    rescue = evidence.counts.get("rescue", (0, 0))
    other = evidence.counts.get("other", (0, 0))
    noisy = evidence.counts.get("noisy", (0, 0))
    depth_by_strand = tuple(map(sum, zip(lof, rescue, other)))
    raw_by_strand = tuple(map(sum, zip(depth_by_strand, noisy)))
    raw = sum(raw_by_strand)
    depth = sum(depth_by_strand)
    lof_fraction = _ratio(sum(lof), depth)
    rescue_fraction = _ratio(sum(rescue), depth)
    lof_by_strand = tuple(_ratio(count, total) for count, total in zip(lof, depth_by_strand))
    rescue_by_strand = tuple(_ratio(count, total) for count, total in zip(rescue, depth_by_strand))
    noisy_fraction = _ratio(sum(noisy), raw)
    named_other_counts = [
        sum(counts)
        for allele, counts in getattr(evidence, "allele_counts", {}).items()
        if allele not in {"assembly", evidence.rescue_allele}
    ]
    unnamed_other = max(0, sum(other) - sum(named_other_counts))
    other_peak_fraction = _ratio(max([unnamed_other, *named_other_counts]), depth)
    rescue_peak_margin = rescue_fraction - max(lof_fraction, other_peak_fraction)
    low_mapq, competing, flags = _evidence_flags(evidence, settings)
    platform_settings = settings[platform]
    ambiguous = tuple(getattr(evidence, "local_ambiguous_by_strand", (0, 0)))
    if (len(ambiguous) != 2 or sum(ambiguous) != getattr(evidence, "local_ambiguous", 0)
            or any(not 0 <= a <= n for a, n in zip(ambiguous, depth_by_strand))):
        raise ValueError(f"Inconsistent local ambiguity counts for {platform}")
    # Both fractions use the complete callable population of this window.
    # A few molecules on a sparsely covered strand must not dominate the vote.
    fraction = _ratio(sum(ambiguous), depth)
    single_fraction = _ratio(max(ambiguous), depth)
    result = _PlatformDecision(
        raw_anchored_depth=raw,
        raw_anchored_depth_by_strand=raw_by_strand,
        called_depth=depth,
        called_depth_by_strand=depth_by_strand,
        effective_depth=depth,
        depth_by_strand=depth_by_strand,
        lof_fraction=lof_fraction,
        rescue_fraction=rescue_fraction,
        lof_fraction_by_strand=lof_by_strand,
        rescue_fraction_by_strand=rescue_by_strand,
        rescue_allele=evidence.rescue_allele,
        noisy_fraction=noisy_fraction,
        max_noisy_fraction=platform_settings["max_noisy_fraction"],
        local_ambiguous=sum(ambiguous),
        local_ambiguous_by_strand=ambiguous,
        local_ambiguous_fraction=fraction,
        local_ambiguous_single_strand_fraction=single_fraction,
        **_local_guards(evidence, ambiguous, depth, platform_settings),
        low_mapq_fraction=low_mapq,
        competing_fraction=competing,
        competition_observed=getattr(evidence, "competition_observed", None),
        depth_ratio=evidence.depth_ratio,
        **_anchor_guards(evidence, raw),
        mapping_flags=flags,
        enough_depth=(
            depth >= settings["min_effective_depth"]
            and min(depth_by_strand) >= settings["min_per_strand"]
        ),
        lof_veto=(
            sum(lof) >= platform_settings["lof_veto_min_total"]
            and min(lof) >= platform_settings["lof_veto_min_per_strand"]
            and lof_fraction >= platform_settings["lof_veto_min_fraction"]
        ),
        other_peak_fraction=other_peak_fraction,
        rescue_peak_margin=rescue_peak_margin,
    )
    if platform == "hifi" and raw:
        confidence = platform_settings["non_restoration_confidence"]
        # The LOF bound uses called molecules. The broader upper bound
        # explicitly includes every anchored molecule that failed to restore.
        if depth:
            result.lof_upper = _exact_upper(sum(lof), depth, confidence)
        result.non_restoration_upper = _exact_upper(raw - sum(rescue), raw, confidence)
        result.minimum_exact_depth = math.ceil(
            math.log1p(-confidence) / math.log1p(-platform_settings["max_lof_upper"])
        )
    if not result.enough_depth:
        return result
    if noisy_fraction > result.max_noisy_fraction:
        result.strand_or_noisy = True
        return result

    if lof_fraction >= settings["true_lof_min_fraction"]:
        if min(lof_by_strand) >= settings["true_lof_min_per_strand_fraction"]:
            result.opinion = "lof"
        else:
            result.strand_or_noisy = True
        return result

    balanced_votes = (
        evidence.rescue_allele is not None
        and sum(lof) >= settings["het_min_per_allele"]
        and sum(rescue) >= settings["het_min_per_allele"]
        and _ratio(sum(lof) + sum(rescue), depth) >= settings["het_min_combined_fraction"]
        and settings["het_min_fraction"] <= lof_fraction <= settings["het_max_fraction"]
        and settings["het_min_fraction"] <= rescue_fraction <= settings["het_max_fraction"]
    )
    if balanced_votes:
        result.fisher_p = _fisher_two_sided(lof, rescue)
        # Fisher and the effect size use the same two alleles and strand totals.
        result.strand_af_delta = abs(
            _ratio(lof[0], lof[0] + rescue[0]) - _ratio(lof[1], lof[1] + rescue[1])
        )
        if (
            min(*lof, *rescue) >= settings["het_min_per_allele_per_strand"]
            and result.fisher_p >= settings["het_min_fisher_p"]
            and result.strand_af_delta <= settings["het_max_strand_af_delta"]
        ):
            result.opinion = "het"
        else:
            result.strand_or_noisy = True
        return result

    threshold = "min_rescue_homopolymer_fraction" if homopolymer else "min_rescue_fraction"
    strand_threshold = (
        "min_rescue_homopolymer_per_strand_fraction"
        if homopolymer
        else "min_rescue_per_strand_fraction"
    )
    if evidence.rescue_allele is None or rescue_fraction < platform_settings[threshold]:
        return result
    if min(rescue_by_strand) < platform_settings[strand_threshold]:
        result.strand_or_noisy = True
        return result
    if platform == "ont" and (
        lof_fraction > platform_settings["max_lof_fraction_for_rescue"]
        or rescue_peak_margin + 1e-12 < platform_settings["min_rescue_peak_margin"]
    ):
        return result

    result.opinion = "rescue"
    return result


def _rna_context(evidence, assessment, dna_opinions):
    """RNA can be depleted by expression, decay or allele-specific effects."""
    if not evidence.raw_molecules:
        expression = "NO_COVERAGE"
    elif not assessment.enough_depth:
        expression = "INSUFFICIENT_CALLABLE_COVERAGE"
    else:
        expression = "COVERED"
    discordant = bool(
        dna_opinions & {"lof", "het"}
        and assessment.opinion
        and assessment.opinion not in dna_opinions
    )
    return {
        "role": "AUXILIARY_RESTORATION_ONLY",
        "expression_status": expression,
        "raw_fragments": evidence.raw_molecules,
        "raw_anchored_depth": assessment.raw_anchored_depth,
        "called_depth": assessment.called_depth,
        "library_count": getattr(evidence, "library_count", None),
        "splice_skipped": getattr(evidence, "splice_skipped", None),
        "nonunique": getattr(evidence, "nonunique", None),
        "mate_conflict": getattr(evidence, "mate_conflict", None),
        "discordant_with_dna_lof": discordant,
        "nmd_or_allele_specific_expression_compatible": bool(
            not assessment.enough_depth or discordant
            or ("het" in dna_opinions and assessment.opinion != "het")
        ),
        "causal_inference": "UNDETERMINED",
    }


def classify(
    evidence: list["PlatformEvidence"],
    homopolymer: bool,
    config: dict[str, Any],
    *,
    event_is_indel: bool = True,
) -> Decision:
    """Assess DNA genotypes before consulting expression for restoration."""
    settings = config["thresholds"]
    by_platform = {item.platform.casefold(): item for item in evidence}
    if len(by_platform) != len(evidence) or not by_platform:
        raise ValueError("Triage needs one record per supplied platform")
    rna = "illumina_rnaseq"
    if by_platform.keys() - {"hifi", "ont", "illumina_wgs", rna}:
        raise ValueError("Unsupported platform for triage")
    policy = settings["ont_long_hp_policy"]
    if policy not in {"require_agreement", "conflict_veto_only"}:
        raise ValueError("Unknown ont_long_hp_policy")
    min_hp = settings["ont_long_hp_min_length"]
    if type(min_hp) is not int or min_hp <= 0:
        raise ValueError("ont_long_hp_min_length must be a positive integer")

    platforms = {
        name: _assess_platform(item, name, homopolymer, settings)
        for name, item in sorted(by_platform.items())
    }
    # A shorter G core may resolve nearby mismatches. Keep all vetoes from
    # the original projection so a window change cannot hide a safety signal.
    originals = {
        name: _assess_platform(item.original_window, name, homopolymer, settings)
        for name, item in by_platform.items()
        if getattr(item, "original_window", None) is not None
    }
    dna = {name: result for name, result in platforms.items() if name != rna}
    dna_opinions = {result.opinion for result in dna.values()}
    lengths = [getattr(by_platform[p], "homopolymer_length", 0) for p in ("hifi", "ont") if p in dna]
    hp_length = max(lengths, default=0)
    if homopolymer and not hp_length and rna not in platforms:
        # Count-only callers may know the HP category but lack its exact length.
        hp_length = config["evidence"]["homopolymer_min_length"]
    veto_only = (
        policy == "conflict_veto_only" and "hifi" in dna and "ont" in dna
        and hp_length >= min_hp
    )
    details = {
        "platforms": {name: asdict(result) for name, result in platforms.items()},
        "ont_long_hp_policy": policy,
        "ont_long_hp_min_length": min_hp,
        "ont_conflict_veto_only_active": veto_only,
        "hifi_ont_hp_length": hp_length,
    }
    if originals:
        details["original_windows"] = {name: asdict(value) for name, value in originals.items()}
    if rna in platforms:
        details["rna"] = _rna_context(by_platform[rna], platforms[rna], dna_opinions)

    def insufficient(reason: str, policy_block: str | None = None) -> Decision:
        if policy_block:
            details["policy_block"] = policy_block
        return Decision(INSUFFICIENT_EVIDENCE_UNRESOLVED, reason, details=details)

    def conflict(reason: str) -> Decision:
        return Decision(PLATFORM_DISCORDANT_UNRESOLVED, reason, details=details)

    windows = {name: [result] for name, result in platforms.items()}
    for name, old in originals.items():
        windows[name].append(old)
    mapping = [name for name, values in windows.items() if any(v.mapping_flags for v in values)]
    local = [name for name, values in windows.items() if any(v.local_ambiguous_veto for v in values)]
    anchors = [
        name for name, values in windows.items()
        if any(frac is not None and frac > settings["max_anchor_failure_fraction"]
               for v in values
               for frac in (v.anchor_failure_fraction, v.structural_anchor_failure_fraction))
    ]
    lof_veto = [name for name, values in windows.items() if any(v.lof_veto for v in values)]
    gaps = [name for name, item in by_platform.items()
            if item.n_gap or (name in originals and item.original_window.n_gap)]
    details.update(
        local_ambiguity_platforms=local,
        mapping_blocking_platforms=mapping,
        anchor_blocking_platforms=anchors,
        lof_veto_platforms=lof_veto,
    )
    borderline = "MULTI_ALLELIC_OR_BORDERLINE_AF"
    noisy = "STRAND_BIAS_OR_NOISY_ALLELES"
    low_depth = "LOW_EFFECTIVE_DEPTH"
    if not dna:
        return insufficient(low_depth, "RNA_REQUIRES_GENOMIC_DNA")
    if dna.keys() & set(gaps):
        return insufficient("N_GAP_IN_WINDOW")
    if dna.keys() & set(mapping):
        return Decision(AMBIGUOUS_PARALOG_OR_MAPPING, "MAPPING_AMBIGUITY", details=details)
    if len(dna_opinions - {None}) > 1:
        return conflict("PLATFORM_CALL_CONFLICT")
    if len({v.rescue_allele for v in dna.values() if v.opinion in {"het", "rescue"}}) > 1:
        return conflict("PLATFORM_ALLELE_CONFLICT")
    if dna.keys() & set(local):
        return insufficient(borderline, "AMBIGUOUS_LOCAL_HAPLOTYPE")
    if not all(result.enough_depth for result in dna.values()):
        return insufficient(low_depth)
    # RNA expression, disagreement or mapping quality cannot reverse a DNA
    # genotype. Only a restoration call needs further orthogonal checks.
    if dna_opinions == {"lof"}:
        return Decision(CONFIRMED_TRUE_LOF, "ASSEMBLY_LOF_SUPPORTED", details=details)
    if dna_opinions == {"het"}:
        return Decision(HETEROZYGOUS_LOF, "BALANCED_BIALLELIC_LOF", details=details)

    hifi = dna.get("hifi")
    if not hifi or hifi.opinion != "rescue":
        if dna_opinions == {"rescue"}:
            if homopolymer and len(platforms) == 1:
                return insufficient("SINGLE_PLATFORM_HOMOPOLYMER_NEEDS_ORTHOGONAL")
            block = "SINGLE_PLATFORM_ONT_REQUIRES_HIFI" if set(platforms) == {"ont"} else "RESCUE_REQUIRES_HIFI"
            return insufficient(low_depth, block)
        return insufficient(noisy if any(v.strand_or_noisy for v in dna.values()) else borderline)

    if gaps:
        return insufficient("N_GAP_IN_WINDOW")
    if mapping:
        return Decision(AMBIGUOUS_PARALOG_OR_MAPPING, "MAPPING_AMBIGUITY", details=details)
    if local:
        return insufficient(borderline, "AMBIGUOUS_LOCAL_HAPLOTYPE")
    if not all(v.enough_depth for v in platforms.values()):
        return insufficient(low_depth)
    if any(v.noisy_fraction > v.max_noisy_fraction for v in platforms.values()):
        return insufficient(noisy, "EXCESSIVE_NOISY_FRACTION")
    if rna in platforms and platforms[rna].opinion in {"het", "lof"}:
        return conflict("PLATFORM_CALL_CONFLICT")
    if any(v.rescue_allele is not None and v.rescue_allele != hifi.rescue_allele
           for v in platforms.values()):
        return conflict("PLATFORM_ALLELE_CONFLICT")
    if lof_veto:
        return insufficient(borderline, "BOTH_STRANDS_LOF_VETO")
    if anchors:
        return insufficient(noisy, "EXCESSIVE_ANCHOR_FAILURE")
    for name, result in platforms.items():
        if result.opinion == "rescue":
            continue
        if name == "ont" and veto_only and result.opinion is None:
            continue
        return insufficient(noisy if result.strand_or_noisy else borderline)

    if len(platforms) == 1:
        if homopolymer and not settings["single_platform_hifi_allow_homopolymer"]:
            return insufficient("SINGLE_PLATFORM_HOMOPOLYMER_NEEDS_ORTHOGONAL")
        if hifi.called_depth < settings["single_platform_hifi_min_effective_depth"]:
            return insufficient(low_depth, "SINGLE_PLATFORM_HIFI_MIN_DEPTH")
        prefix = "single_platform_hifi_min_rescue" + ("_homopolymer" if homopolymer else "")
        if hifi.rescue_fraction < settings[prefix + "_fraction"]:
            return insufficient(borderline, "SINGLE_PLATFORM_HIFI_RESCUE_FRACTION")
        if min(hifi.rescue_fraction_by_strand) < settings[prefix + "_per_strand_fraction"]:
            return insufficient(noisy, "SINGLE_PLATFORM_HIFI_RESCUE_STRAND")
    if hifi.called_depth < hifi.minimum_exact_depth:
        return insufficient(low_depth, "HIFI_EXACT_BOUND_REQUIRES_MORE_DEPTH")
    hifi_settings = settings["hifi"]
    if hifi.lof_upper > hifi_settings["max_lof_upper"]:
        return insufficient(borderline, "HIFI_LOF_BOUND")
    limit = "max_homopolymer_non_restoration_upper" if homopolymer else "max_non_restoration_upper"
    if hifi.non_restoration_upper > hifi_settings[limit]:
        return insufficient(borderline, "HIFI_NON_RESTORATION_BOUND")
    subtype = (
        "homopolymer_indel_error" if homopolymer and event_is_indel
        else "non_homopolymer_base_error"
    )
    return Decision(ASSEMBLY_POLISHING_ERROR, "EXACT_RESCUE_SUPPORTED", subtype, details)
