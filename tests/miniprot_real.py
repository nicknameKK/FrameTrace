"""Run real miniprot against known synthetic edits, then audit independent EQX BAMs."""

import argparse
import csv
from dataclasses import dataclass
import hashlib
import json
from pathlib import Path
import random
import subprocess

import pysam

from frametrace.cli import main, tsv
from frametrace.scan import reverse_complement, translate_codon


ERROR = "ASSEMBLY_POLISHING_ERROR"
HET = "HETEROZYGOUS_LOF"
TRUE = "CONFIRMED_TRUE_LOF"
CODONS = dict(zip("ACDEFGHIKLMNPQRSTVWY", (
    "GCT", "TGC", "GAT", "GAA", "TTC", "GGT", "CAT", "ATC", "AAG", "CTG",
    "ATG", "AAC", "CCT", "CAA", "CGT", "TCC", "ACT", "GTT", "TGG", "TAC",
)))
EDIT_AA = 77
INTRON = "GTAAGT" + "TTTCTTCTTCCTTCTTCTTC" * 4 + "TTTTCAG"


@dataclass(frozen=True)
class Case:
    name: str
    op: str
    strand: str
    seed: int
    label: str | None
    homopolymer: bool = False


CASES = (
    Case("extra_1", "1F", "+", 31, ERROR),
    Case("extra_2_rev", "2F", "-", 32, ERROR),
    Case("short_1", "1G", "+", 33, ERROR),
    Case("short_2_rev", "2G", "-", 34, ERROR),
    Case("short_1_het", "1G", "+", 35, HET),
    Case("short_2_true", "2G", "+", 36, TRUE),
    Case("stop", "ptc", "+", 37, ERROR),
    Case("split_stop_u", "U", "+", 38, None),
    Case("split_stop_v_rev", "V", "-", 39, None),
)
HOMOPOLYMER_CASES = (
    Case("short_1_homopolymer", "1G", "+", 41, ERROR, True),
    Case("short_2_homopolymer_rev", "2G", "-", 42, ERROR, True),
)


@dataclass(frozen=True)
class Fixture:
    case: Case
    protein: str
    genome: str
    change_at: int
    sequence_ref: str
    restoring_alt: str
    event_positions: tuple[int, ...]


def build_fixture(case):
    rng = random.Random(case.seed)
    protein = [rng.choice(tuple(CODONS)) for _ in range(172)]
    protein[0] = "M"
    protein[EDIT_AA - 1] = "D"
    protein[EDIT_AA] = "W" if case.op.endswith("G") else "Q" if case.op in {"ptc", "U", "V"} else "N"
    protein[EDIT_AA + 1] = "P"
    if case.homopolymer:
        protein[EDIT_AA:EDIT_AA + 3] = "KKN"
    codons = [CODONS[aa] for aa in protein]
    if case.homopolymer:
        codons[EDIT_AA:EDIT_AA + 2] = ["AAA", "AAA"]
    codon_start = 40 + EDIT_AA * 3
    sequence = "CCTC" * 10 + "".join(codons) + "TAA" + "CGCT" * 10
    event_start = codon_start
    if case.op.endswith("F"):
        change_at = event_start
        ref, alt = ("C" if case.op == "1F" else "CG"), ""
        sequence = sequence[:change_at] + ref + sequence[change_at:]
        positions = tuple(range(event_start, event_start + len(ref)))
    elif case.op.endswith("G"):
        short_length = int(case.op[0])
        # Trp has a unique codon. Retain G for 1G and TG for 2G.
        if case.homopolymer:
            change_at, ref, alt = event_start + short_length, "", "A" * (3 - short_length)
        elif short_length == 1:
            change_at, ref, alt = event_start, "", "TG"
        else:
            change_at, ref, alt = event_start + 2, "", "G"
        sequence = sequence[:change_at] + sequence[change_at + len(alt):]
        positions = tuple(range(event_start, event_start + short_length))
    else:
        change_at, ref, alt = event_start, "T", "C"
        sequence = sequence[:change_at] + ref + sequence[change_at + 1:]
        positions = tuple(range(event_start, event_start + 3))
        if case.op in {"U", "V"}:
            shift = 1 if case.op == "U" else 2
            intron_start = event_start + shift
            sequence = sequence[:intron_start] + INTRON + sequence[intron_start:]
            positions = tuple(pos if pos < intron_start else pos + len(INTRON) for pos in positions)
    if case.strand == "-":
        change_at = len(sequence) - change_at - len(ref)
        positions = tuple(len(sequence) - 1 - pos for pos in positions)
        sequence = reverse_complement(sequence)
        ref, alt = reverse_complement(ref), reverse_complement(alt)
    return Fixture(case, "".join(protein), sequence, change_at, ref, alt, positions)


def read_tsv(file):
    with file.open(encoding="utf-8", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def build_bam(file, fixtures, platform):
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": f.case.name, "LN": len(f.genome)} for f in fixtures],
              "PG": [{"ID": "frametrace_fixture", "PN": "frametrace_fixture"}]}
    with pysam.AlignmentFile(str(file), "wb", header=header) as bam:
        for reference_id, fixture in enumerate(fixtures):
            if fixture.case.label is None:
                continue
            genome = fixture.genome
            site = fixture.change_at
            end = site + len(fixture.sequence_ref)
            left = genome[site - 55:site]
            right = genome[end:end + 55]
            for reverse in range(2):
                for index in range(22):
                    restore = fixture.case.label == ERROR or (fixture.case.label == HET and index < 11)
                    fragment = fixture.restoring_alt if restore else fixture.sequence_ref
                    read = pysam.AlignedSegment(bam.header)
                    read.query_name = f"{fixture.case.name}-{platform}-{reverse}-{index}"
                    read.flag = 16 if reverse else 0
                    read.reference_id = reference_id
                    read.reference_start = site - len(left)
                    read.mapping_quality = 60
                    read.set_tag("AS", 100)
                    read.set_tag("s1", 100)
                    read.set_tag("s2", 10)
                    if not restore:
                        read.cigartuples = [(7, len(left) + len(fragment) + len(right))]
                    else:
                        if not fixture.sequence_ref:
                            change = (1, len(fragment))
                        elif not fragment:
                            change = (2, len(fixture.sequence_ref))
                        else:
                            change = (8, len(fragment))
                        read.cigartuples = [(7, len(left)), change, (7, len(right))]
                    read.query_sequence = left + fragment + right
                    read.query_qualities = [40] * len(read.query_sequence)
                    bam.write(read)
    pysam.index(str(file))


def equivalent_homopolymer_restoration(fixture, candidate, metadata):
    genome = fixture.genome
    start = int(candidate["start"])
    clean = genome[:fixture.change_at] + fixture.restoring_alt + genome[fixture.change_at:]
    for point in metadata.get("insertion_breakpoints", []):
        edited = genome[:point] + fixture.restoring_alt + genome[point:]
        if edited != clean:
            continue
        offset = point - start
        ref = candidate["ref"]
        codon = ref[:offset] + fixture.restoring_alt + ref[offset:]
        if candidate["strand"] == "-":
            codon = reverse_complement(codon)
        if translate_codon(codon) == metadata.get("expected_amino_acid"):
            return True
    return False


def check_projection(root, gff, fixtures, rows, unresolved):
    paf = {}
    for line in gff.read_text(encoding="utf-8").splitlines():
        if line.startswith("##PAF\t"):
            fields = line.split("\t")[1:]
            if fields[0] == f"pep_{fields[5]}":
                paf.setdefault(fields[5], []).append(fields)
    report = []
    for fixture in fixtures:
        case = fixture.case
        hits = paf.get(case.name, [])
        tags = {tag[:2]: tag[5:] for tag in hits[0][12:]} if len(hits) == 1 else {}
        cg = tags.get("cg", "")
        cs = tags.get("cs", "")
        candidates = [row for row in rows if row["chrom"] == case.name]
        unknown = [row for row in unresolved if row["chrom"] == case.name]
        present = bool(cg) and bool(cs) and hits[0][4] == case.strand
        if case.op == "ptc":
            present &= "*taaQ" in cs
        elif case.op in {"U", "V"}:
            present &= f"{len(INTRON) + 3}{case.op}" in cg
        else:
            present &= case.op in cg
        if case.label is None:
            present &= len(unknown) == 1 and not candidates
            if unknown:
                present &= unknown[0].get("codon_positions") == list(fixture.event_positions)
                present &= unknown[0].get("reason_code") == "splice_junction_codon"
        else:
            present &= len(candidates) == 1 and not unknown
            if candidates:
                row = candidates[0]
                metadata = json.loads(row["metadata"])
                present &= row["strand"] == case.strand
                if case.homopolymer:
                    present &= equivalent_homopolymer_restoration(fixture, row, metadata)
                else:
                    present &= int(row["start"]) == min(fixture.event_positions)
                if case.op.endswith("G"):
                    present &= metadata.get("missing_base_count") == 3 - int(case.op[0])
                    if not case.homopolymer:
                        present &= metadata.get("expected_amino_acid") == "W"
                        present &= fixture.change_at in metadata.get("insertion_breakpoints", [])
                elif case.op == "ptc":
                    present &= metadata.get("expected_amino_acid") == "Q"
        report.append(dict(case=case.name, expected_case=case.op, strand=case.strand, cg=cg, cs=cs,
                           expected_codon_positions=json.dumps(fixture.event_positions),
                           scan_rows=len(candidates), unlocalized_rows=len(unknown), passed=int(present)))
    tsv(root / "projection_checks.tsv", tuple(report[0]), report)
    failed = [row["case"] for row in report if not row["passed"]]
    if failed:
        raise AssertionError(f"Real miniprot/scan checks failed: {', '.join(failed)}")


def run(root, miniprot, projection_only, include_homopolymers):
    root.mkdir(parents=True)
    fasta = root / "reference.fa"
    peptides = root / "queries.faa"
    gff = root / "projection.gff3"
    cases = CASES + HOMOPOLYMER_CASES if include_homopolymers else CASES
    fixtures = [build_fixture(case) for case in cases]
    fasta.write_text("".join(f">{f.case.name}\n{f.genome}\n" for f in fixtures), encoding="ascii")
    peptides.write_text("".join(f">pep_{f.case.name}\n{f.protein}\n" for f in fixtures), encoding="ascii")
    pysam.faidx(str(fasta))
    command = [str(miniprot), "--gff", "-t", "1", str(fasta), str(peptides)]
    version = subprocess.run([str(miniprot), "--version"], capture_output=True, text=True, check=True)
    with gff.open("wb") as output, (root / "miniprot.log").open("wb") as log:
        subprocess.run(command, stdout=output, stderr=log, check=True)
    (root / "PARAMETERS.json").write_text(json.dumps({"miniprot_version": version.stdout.strip(),
                                                      "miniprot_argv": command,
                                                      "projection_only": projection_only,
                                                      "include_homopolymers": include_homopolymers,
                                                      "n_per_strand_per_platform": 22}, indent=2) + "\n",
                                         encoding="utf-8")
    assets = {fasta: "reference", Path(str(fasta) + ".fai"): "reference_index",
              peptides: "protein_queries", gff: "real_miniprot_projection"}
    scan_dir = root / "scan"
    if main(["scan", "--fasta", str(fasta), "--gff", str(gff), "--out-dir", str(scan_dir)]):
        raise AssertionError("scan command failed")
    candidates = scan_dir / "candidates.tsv"
    rows = read_tsv(candidates)
    unresolved = json.loads((scan_dir / "scan_unlocalized.json").read_text(encoding="utf-8"))
    try:
        with (scan_dir / "scan_unlocalized.tsv").open(encoding="utf-8", newline="") as handle:
            fields = csv.DictReader(handle, delimiter="\t").fieldnames or []
            if "reason_code" not in fields or "reason" in fields:
                raise AssertionError(f"Unexpected scan diagnostics columns: {fields}")
        check_projection(root, gff, fixtures, rows, unresolved)
        if not projection_only:
            audit_dir = root / "audit"
            args = ["audit", "--fasta", str(fasta), "--candidates", str(candidates),
                    "--out-dir", str(audit_dir)]
            for platform in ("hifi", "ont"):
                bam = root / f"synthetic_{platform}.bam"
                build_bam(bam, fixtures, platform)
                assets[bam] = f"synthetic_{platform}"
                assets[Path(str(bam) + ".bai")] = f"synthetic_{platform}_index"
                args.extend(("--bam", f"{platform}={bam}"))
            if main(args):
                raise AssertionError("audit command failed")
            label_by_chrom = {f.case.name: f.case.label for f in fixtures}
            truth = root / "truth.tsv"
            tsv(truth, ("id", "expected_label"), (dict(id=row["id"], expected_label=label_by_chrom[row["chrom"]])
                                                 for row in rows))
            predictions = audit_dir / "audit.tsv"
            if main(["benchmark", "--truth", str(truth), "--predictions", str(predictions),
                     "--out-dir", str(root / "benchmark")]):
                raise AssertionError("benchmark command failed")
            hp_chroms = {fixture.case.name for fixture in fixtures if fixture.case.homopolymer}
            mismatches = [row["chrom"] for row in read_tsv(predictions)
                          if row["label"] != label_by_chrom[row["chrom"]]
                          or (row["chrom"] in hp_chroms and row["subtype"] != "homopolymer_indel_error")]
            if mismatches:
                raise AssertionError(f"Real miniprot scan-to-audit checks failed: {', '.join(mismatches)}")
    finally:
        manifest = root / "INPUT_MANIFEST.tsv"
        tsv(manifest, ("role", "path", "bytes", "sha256"),
            (dict(role=role, path=str(p.relative_to(root)), bytes=p.stat().st_size,
                  sha256=hashlib.sha256(p.read_bytes()).hexdigest()) for p, role in assets.items()))
        files = sorted(path for path in root.rglob("*") if path.is_file())
        sha = root / "SHA256SUMS.txt"
        sha.write_text("".join(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.relative_to(root).as_posix()}\n"
                               for p in files if p != sha), encoding="ascii")
    print(f"Real miniprot projection checks passed: {len(fixtures)}")
    if not projection_only:
        print(f"Real miniprot scan-to-audit site checks passed: {len(rows)}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output_dir", type=Path)
    parser.add_argument("miniprot", type=Path)
    parser.add_argument("--projection-only", action="store_true")
    parser.add_argument("--homopolymer-g", action="store_true")
    options = parser.parse_args()
    run(options.output_dir, options.miniprot, options.projection_only, options.homopolymer_g)
