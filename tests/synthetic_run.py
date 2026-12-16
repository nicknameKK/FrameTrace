"""Build fixed EQX fixtures and run scan, audit and independent scoring."""
import csv
import json
import shutil
import sys
from dataclasses import dataclass
from pathlib import Path

import pysam

from frametrace.cli import CANDIDATE_FIELDS, check_alignment, main, normalize_candidate_fields, tsv
from frametrace.scan import Candidate


LOF = "CONFIRMED_TRUE_LOF"
HET = "HETEROZYGOUS_LOF"
ERROR = "ASSEMBLY_POLISHING_ERROR"
DISCORDANT = "PLATFORM_DISCORDANT_UNRESOLVED"
MAPPING = "AMBIGUOUS_PARALOG_OR_MAPPING"
UNRESOLVED = "INSUFFICIENT_EVIDENCE_UNRESOLVED"
BORDERLINE = "MULTI_ALLELIC_OR_BORDERLINE_AF"


def votes(**values):
    return values


@dataclass(frozen=True)
class Case:
    name: str
    expected: str
    hifi: dict
    ont: dict | None = None
    reason: str | None = None
    hp: bool = False
    gap: bool = False
    experimental: bool = False


CASES = [
    Case("confirmed", LOF, votes(lof=(12, 12)), votes(lof=(10, 10))),
    Case("heterozygous", HET, votes(lof=(6, 6), rescue=(6, 6)), votes(lof=(5, 5), rescue=(5, 5))),
    Case("polishing_error", ERROR, votes(rescue=(20, 20)), votes(rescue=(12, 12))),
    Case("cross_platform_conflict", DISCORDANT, votes(lof=(12, 12)), votes(rescue=(12, 12))),
    Case("low_mapq_and_unknown", MAPPING, votes(lof=(10, 10), low=(4, 4), unknown=(1, 1))),
    Case("competing_minimap2_s2_s1", MAPPING, votes(lof=(12, 12), s2=(4, 4))),
    Case("competing_secondary_as", MAPPING, votes(lof=(12, 12), secondary=(4, 4))),
    Case("competing_both_score_sources", MAPPING, votes(lof=(12, 12), both_scores=(4, 4))),
    Case("n_gap", UNRESOLVED, votes(lof=(12, 12)), reason="N_GAP_IN_WINDOW", gap=True),
    Case("low_depth", UNRESOLVED, votes(lof=(4, 4)), reason="LOW_EFFECTIVE_DEPTH"),
    Case("strand_bias", UNRESOLVED, votes(lof=(12, 0), rescue=(0, 12)), reason="STRAND_BIAS_OR_NOISY_ALLELES"),
    Case("borderline_af", UNRESOLVED, votes(lof=(4, 4), rescue=(16, 16)), reason=BORDERLINE),
    Case("single_hp_blocked", UNRESOLVED, votes(rescue=(25, 25)),
         reason="SINGLE_PLATFORM_HOMOPOLYMER_NEEDS_ORTHOGONAL", hp=True),
    Case("single_hp_enabled", ERROR, votes(rescue=(25, 25)), hp=True, experimental=True),
    Case("single_nonhp", ERROR, votes(rescue=(25, 25))),
    Case("linked_flank_snp_heterozygote", HET, votes(lof_flank_snp=(25, 25), rescue=(25, 25))),
    Case("ont_flank_edits_and_distal_low_bq", ERROR, votes(rescue=(20, 20)),
         votes(rescue_ont_flanks=(10, 10))),
    Case("no_anchor_guard", UNRESOLVED, votes(lof_bad_flank=(10, 10), rescue=(25, 25)),
         reason="STRAND_BIAS_OR_NOISY_ALLELES"),
    Case("single_floor_34", UNRESOLVED, votes(rescue=(17, 17)), reason="LOW_EFFECTIVE_DEPTH"),
    Case("single_floor_35", ERROR, votes(rescue=(18, 17))),
    Case("single_floor_49", ERROR, votes(rescue=(24, 25))),
    Case("net_shift_conflict", UNRESOLVED, votes(rescue=(20, 20)),
         votes(rescue_extra_deletion=(10, 10))),
    Case("hifi_exact_floor_28", UNRESOLVED, votes(rescue=(14, 14)), votes(rescue=(10, 10)),
         reason="LOW_EFFECTIVE_DEPTH"),
    Case("hifi_exact_floor_29", ERROR, votes(rescue=(14, 15)), votes(rescue=(10, 10))),
    Case("ont_hp_noise_at_75_percent", ERROR, votes(rescue=(20, 20)),
         votes(rescue=(8, 7), other=(1, 2), lof=(1, 1)), hp=True),
    Case("ont_veto_strand_count_below_floor", ERROR, votes(rescue=(20, 20)),
         votes(rescue=(19, 17), lof=(1, 3)), hp=True),
    Case("ont_veto_exact_floor", UNRESOLVED, votes(rescue=(20, 20)),
         votes(rescue=(18, 18), lof=(2, 2)), reason=BORDERLINE, hp=True),
    Case("hifi_veto_below_fraction", ERROR, votes(rescue=(95, 96), lof=(5, 4)), votes(rescue=(12, 12))),
    Case("hifi_veto_exact_fraction", UNRESOLVED, votes(rescue=(95, 95), lof=(5, 5)), votes(rescue=(12, 12)),
         reason=BORDERLINE),
]
SITE = 100


def flank_fixture(sequence, start, end, outcome):
    changes = {}
    if outcome == "lof_flank_snp":
        changes[SITE - 7] = "snp"
    elif outcome == "lof_bad_flank":
        changes.update({SITE - k: "snp" for k in (8, 7, 6)})
    elif outcome in ("rescue_ont_flanks", "rescue_extra_deletion"):
        changes.update({SITE - 6: "deletion" if outcome == "rescue_extra_deletion" else "snp",
                        SITE: "deletion", SITE + 7: "snp"})
    allele, qualities, cigar = [], [], []
    for position in range(start, end):
        base = sequence[position]
        change = changes.get(position)
        operation = 2 if change == "deletion" else 8 if change == "snp" else 7
        if operation != 2:
            allele.append(("C" if base == "A" else "A") if operation == 8 else base)
            qualities.append(5 if outcome == "rescue_ont_flanks" and position == SITE - 9 else 40)
        if cigar and cigar[-1][0] == operation:
            cigar[-1] = (operation, cigar[-1][1] + 1)
        else:
            cigar.append((operation, 1))
    return "".join(allele), qualities, cigar


def reference_sequence(case):
    sequence = list("AGTC" * 70)
    if case.hp:
        sequence[SITE - 1:SITE + 7] = "ACCCCCCG"
    else:
        sequence[SITE - 1:SITE + 2] = "ACG"
    if case.gap:
        sequence[SITE + 15] = "N"
    return "".join(sequence)


def find_group(case):
    return "hp_enabled" if case.experimental else "dual" if case.ont is not None else "single"


def bam_reads(path, cases, sequences, platform, mode="indel", command_line="minimap2 --eqx --secondary=yes"):
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": case.name, "LN": len(sequences[case.name])} for case in cases],
              "PG": [{"ID": "minimap2", "PN": "minimap2", "CL": command_line}]}
    with pysam.AlignmentFile(path, "wb", header=header) as bam:
        for target, case in enumerate(cases):
            spec = getattr(case, platform)
            serial = 0
            sequence = sequences[case.name]
            start = SITE - 45
            end = SITE + 47
            for outcome, counts in spec.items():
                for strand, count in enumerate(counts):
                    for _ in range(count):
                        serial += 1
                        record = pysam.AlignedSegment(bam.header)
                        record.query_name = f"{case.name}-{platform}-{serial}"
                        record.flag = 16 if strand else 0
                        record.reference_id = target
                        record.reference_start = start
                        record.mapping_quality = {"low": 12, "unknown": 255}.get(outcome, 60)
                        record.set_tag("AS", 100)
                        if outcome != "secondary":
                            record.set_tag("s1", 100)
                            record.set_tag("s2", 95 if outcome == "s2" else 15)
                        before, after = sequence[start:SITE], sequence[SITE:end]
                        cigar = [(7, end - start)]
                        allele = before + after
                        if outcome == "rescue" and mode == "indel":
                            cigar = [(7, len(before)), (2, 1), (7, len(after) - 1)]
                            allele = before + after[1:]
                        elif outcome == "rescue" and mode == "ptc":
                            # TAG -> TCG restores a sense codon.
                            cigar = [(7, len(before) + 1), (8, 1), (7, len(after) - 2)]
                            allele = before + after[0] + "C" + after[2:]
                        elif outcome == "other":
                            cigar = [(7, len(before)), (1, 1), (7, len(after))]
                            allele = before + "C" + after
                        qualities = [40] * len(allele)
                        if outcome in ("lof_flank_snp", "lof_bad_flank", "rescue_ont_flanks", "rescue_extra_deletion"):
                            allele, qualities, cigar = flank_fixture(sequence, start, end, outcome)
                        record.cigartuples = cigar
                        record.query_sequence = allele
                        record.query_qualities = qualities
                        bam.write(record)
                        if outcome in ("secondary", "both_scores"):
                            record.flag |= 256
                            record.set_tag("AS", 95)
                            bam.write(record)
    pysam.index(str(path))


def read_tsv(path):
    with path.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def check_secondary_required(root):
    case = Case("secondary_disabled", MAPPING, votes(lof=(10, 10)))
    sequences = {case.name: reference_sequence(case)}
    directory = root / "secondary_disabled"
    directory.mkdir()
    fasta_path = directory / "synthetic.fa"
    fasta_path.write_text(f">{case.name}\n{sequences[case.name]}\n", encoding="ascii")
    pysam.faidx(str(fasta_path))
    log = []
    for number, disabled in enumerate(("--secondary=no", "-N 0", "-N0"), 1):
        bam_path = directory / f"synthetic_{number}.bam"
        bam_reads(bam_path, [case], sequences, "hifi", command_line=f"minimap2 -ax map-hifi {disabled}")
        with pysam.FastaFile(str(fasta_path)) as fasta, pysam.AlignmentFile(str(bam_path)) as bam:
            try:
                check_alignment(bam, fasta, [])
            except ValueError as error:
                if "retain competing alignments" not in str(error):
                    raise
                log.append(f"PASS ({disabled}): {error}")
            else:
                raise AssertionError(f"minimap2 {disabled} input was accepted")
    (directory / "check.log").write_text("\n".join(log) + "\n", encoding="utf-8")


def build_group(root, group, cases, reference_config):
    group_dir = root / group
    group_dir.mkdir()
    config = group_dir / "defaults.toml"
    shutil.copyfile(reference_config, config)
    if group == "hp_enabled":
        config.write_text(config.read_text().replace("single_platform_hifi_allow_homopolymer = false",
                                                    "single_platform_hifi_allow_homopolymer = true"))
    sequences = {case.name: reference_sequence(case) for case in cases}
    fasta = group_dir / "synthetic.fa"
    fasta.write_text("".join(f">{key}\n{sequence}\n" for key, sequence in sequences.items()), encoding="ascii")
    pysam.faidx(str(fasta))
    candidates = group_dir / "candidates.tsv"
    tsv(candidates, CANDIDATE_FIELDS, (
        normalize_candidate_fields(Candidate(case.name, case.name, SITE, "C", "", "frameshift", case.name))
        for case in cases))
    args = ["audit", "--candidates", str(candidates), "--fasta", str(fasta),
            "--config", str(config), "--out-dir", str(group_dir / "audit")]
    for platform in ("hifi", "ont") if group == "dual" else ("hifi",):
        bam = group_dir / f"{platform}.bam"
        bam_reads(bam, cases, sequences, platform)
        args.extend(("--bam", f"{platform}={bam}"))
    if main(args):
        raise AssertionError(f"audit failed for {group}")
    return read_tsv(group_dir / "audit" / "audit.tsv")


def check_ptc(root):
    case = Case("ptc", ERROR, votes(rescue=(25, 25)))
    directory = root / "ptc"
    directory.mkdir()
    fasta = directory / "synthetic.fa"
    sequence = list("AGTC" * 70)
    # The first base of TAG touches a long T run, but the rescued A>C does not.
    sequence[SITE - 9:SITE + 9] = "ATGTTTTTTTAGCCCTGA"
    sequence = "".join(sequence)
    fasta.write_text(f">ptc\n{sequence}\n", encoding="ascii")
    pysam.faidx(str(fasta))
    gff = directory / "synthetic.gff3"
    gff.write_text("##gff-version 3\nptc\tsim\tmRNA\t92\t109\t.\t+\t.\tID=t\n"
                   "ptc\tsim\tCDS\t92\t109\t.\t+\t0\tParent=t\n", encoding="ascii")
    scan_dir = directory / "scan"
    main(["scan", "--fasta", str(fasta), "--gff", str(gff), "--out-dir", str(scan_dir)])
    candidates = scan_dir / "candidates.tsv"
    rows = read_tsv(candidates)
    if len(rows) != 1 or rows[0]["kind"] != "ptc" or rows[0]["ref"] != "TAG":
        raise AssertionError(f"scan did not recover the single internal stop: {rows}")
    bam = directory / "hifi.bam"
    bam_reads(bam, [case], {case.name: sequence}, "hifi", mode="ptc")
    audit_dir = directory / "audit"
    main(["audit", "--candidates", str(candidates), "--fasta", str(fasta),
          "--bam", f"hifi={bam}", "--out-dir", str(audit_dir)])
    row, = read_tsv(audit_dir / "audit.tsv")
    if row["label"] != ERROR or row["subtype"] != "non_homopolymer_base_error" or int(row["homopolymer_length"]) >= 5:
        raise AssertionError(f"PTC recovery did not pass: {row['label']} / {row['reason_code']}")
    return row


def run(root):
    root.mkdir(parents=True, exist_ok=True)
    check_secondary_required(root)
    config = Path(__file__).resolve().parents[1] / "config" / "defaults.toml"
    predicted = []
    for group in ("dual", "single", "hp_enabled"):
        predicted.extend(build_group(root, group, [case for case in CASES if find_group(case) == group], config))
    ptc = check_ptc(root)
    predicted.append(ptc)
    by_id = {row["id"]: row for row in predicted}
    expected = [*[(case.name, case.expected, case.reason) for case in CASES], (ptc["id"], ERROR, None)]
    site_comparisons = []
    for name, label, reason in expected:
        row = by_id[name]
        details = json.loads(row["details"])
        evidence = json.loads(row["platform_evidence"])
        matches = row["label"] == label and (reason is None or reason == row["reason_code"])
        if name.endswith("veto_exact_floor") or name.endswith("veto_exact_fraction"):
            matches &= details.get("policy_block") == "BOTH_STRANDS_LOF_VETO"
        if name.startswith("competing_"):
            matches &= evidence["hifi"]["competing"] == 8
        if name == "ont_hp_noise_at_75_percent":
            matches &= row["subtype"] == "homopolymer_indel_error"
        if name == "linked_flank_snp_heterozygote":
            matches &= evidence["hifi"]["counts"]["lof"] == [25, 25]
        if name == "ont_flank_edits_and_distal_low_bq":
            matches &= evidence["ont"]["counts"]["rescue"] == [10, 10] and evidence["ont"]["no_anchor"] == 0
        if name == "no_anchor_guard":
            matches &= (details.get("policy_block") == "EXCESSIVE_ANCHOR_FAILURE"
                        and evidence["hifi"]["no_anchor"] == 20)
        site_comparisons.append(dict(id=name, expected_label=label, actual_label=row["label"],
                                     expected_reason=reason, actual_reason=row["reason_code"],
                                     passed=int(matches)))
    tsv(root / "case_results.tsv", tuple(site_comparisons[0]), site_comparisons)
    truth = root / "truth.tsv"
    tsv(truth, ("id", "expected_label"), (dict(id=name, expected_label=label) for name, label, _ in expected))
    combined = root / "audit.tsv"
    tsv(combined, tuple(predicted[0]), predicted)
    main(["benchmark", "--truth", str(truth), "--predictions", str(combined),
          "--out-dir", str(root / "benchmark")])
    failed = [row["id"] for row in site_comparisons if not row["passed"]]
    if failed:
        raise AssertionError(f"synthetic cases failed: {', '.join(failed)}")
    print(f"Synthetic BAM cases passed: {len(site_comparisons)}/{len(site_comparisons)}")


if __name__ == "__main__":
    run(Path(sys.argv[1]))
