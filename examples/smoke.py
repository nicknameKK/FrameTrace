"""Offline console smoke test. Write synthetic data into a NEW directory only."""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys

import pysam

EXPECTED = "ASSEMBLY_POLISHING_ERROR"


def require(condition, detail):
    if not condition:
        raise RuntimeError(detail)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify(directory):
    seen = set()
    for line in (directory / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines():
        check, name = line.split("  ", 1)
        require(Path(name).name == name and name not in seen and
                digest(directory / name) == check, f"Manifest mismatch: {name}")
        seen.add(name)
    require(seen == {f.name for f in directory.iterdir() if f.name != "SHA256SUMS.txt"},
            f"Unexpected files: {directory}")


def one(path):
    with path.open(encoding="utf-8", newline="") as f:
        row, = csv.DictReader(f, delimiter="\t")
    return row


def create_inputs(dst):
    # Introduce an internal stop into the assembly only.
    seq = list("AGTC" * 70)
    seq[91:109] = "ATGTTTTTTTAGCCCTGA"
    seq = "".join(seq)
    fa, gff, bam = (dst / n for n in ("assembly.fa", "annotation.gff3", "hifi.bam"))
    fa.write_bytes(f">ptc\n{seq}\n".encode())
    pysam.faidx(str(fa))
    gff.write_bytes(b"##gff-version 3\nptc\tsim\tmRNA\t92\t109\t.\t+\t.\tID=t\n"
                    b"ptc\tsim\tCDS\t92\t109\t.\t+\t0\tParent=t\n")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "ptc", "LN": len(seq),
                      "M5": hashlib.md5(seq.encode(), usedforsecurity=False).hexdigest()}]}
    with pysam.AlignmentFile(str(bam), "wb", header=header) as output:
        for i in range(50):
            record = pysam.AlignedSegment(output.header)
            record.query_name = f"synthetic/{i}/ccs"
            record.flag = 16 if i % 2 else 0
            record.reference_id, record.reference_start = 0, 55
            record.mapping_quality = 60
            record.cigartuples = [(7, 46), (8, 1), (7, 45)]
            record.query_sequence = seq[55:101] + "C" + seq[102:147]
            record.query_qualities = [40] * 92
            record.set_tags([("s1", 100), ("s2", 15), ("AS", 100), ("NM", 1)])
            output.write(record)
    pysam.index(str(bam))
    return fa, gff, bam


def run(dst):
    exe = shutil.which("frametrace")
    require(exe, "Activate the environment containing the installed frametrace command")
    dst.mkdir(parents=True, exist_ok=False)
    version = subprocess.check_output([exe, "--version"], text=True).strip()
    require(version == "FrameTrace 2.1.0", f"Unexpected command version: {version}")
    fa, gff, bam = create_inputs(dst)
    inputs = {p: digest(p) for p in dst.iterdir()}
    scan, audit, bench = (dst / n for n in ("scan", "audit", "benchmark"))
    def cli(action, out, *args):
        subprocess.run([exe, action, *map(str, args), "--out-dir", str(out)], check=True)
        verify(out)
    cli("scan", scan, "--fasta", fa, "--gff", gff)
    candidates = scan / "candidates.tsv"
    event = one(candidates)
    require(event["kind"] == "ptc" and event["ref"] == "TAG", "Missing synthetic stop codon")
    truth = dst / "truth.tsv"
    truth.write_bytes(f"id\texpected_label\n{event['id']}\t{EXPECTED}\n".encode())
    cli("audit", audit, "--fasta", fa, "--candidates", candidates, "--bam", f"hifi={bam}")
    pred = one(audit / "audit.tsv")
    require(pred["label"] == EXPECTED and pred["id"] == event["id"], "Incorrect synthetic call")
    cli("benchmark", bench, "--truth", truth, "--predictions", audit / "audit.tsv")
    metrics = json.loads((bench / "metrics.json").read_bytes())
    require(metrics["assembly_error_recall"]["rate"] == 1 and
            metrics["false_error_rate"]["rate"] is None, "Incorrect synthetic metrics")
    require(all(digest(p) == h for p, h in inputs.items()), "An input file changed")
    print(version, "synthetic CLI PASS", EXPECTED, "FER unavailable")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out", type=Path)
    run(parser.parse_args().out.resolve())
