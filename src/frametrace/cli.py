"""Command-line entry points and per-run provenance."""
import argparse
import csv
import hashlib
import json
import platform
import re
import shlex
import sys
import tomllib
from contextlib import ExitStack, contextmanager
from dataclasses import asdict
from pathlib import Path
from tempfile import TemporaryDirectory

from . import __version__, score
from .evidence import collect_evidence, evidence_dict
from .scan import Candidate, scan_candidates
from .triage import classify


CANDIDATE_FIELDS = ("id", "chrom", "start", "ref", "alt", "kind", "transcript", "strand", "metadata")
PLATFORMS = ("hifi", "ont", "illumina_wgs", "illumina_rnaseq")
# Parallel filesystems can advertise a 16 MiB block size for every open file.
IO_BUFFER = 256 * 1024


def sha256(path):
    with Path(path).open("rb", buffering=IO_BUFFER) as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def _tsv_writer(handle, fields):
    writer = csv.DictWriter(handle, fields, delimiter="\t", lineterminator="\n")
    writer.writeheader()
    return writer


def tsv(path, fields, rows):
    with path.open("w", encoding="utf-8", newline="", buffering=IO_BUFFER) as handle:
        _tsv_writer(handle, fields).writerows(rows)


def _write_text(path, text):
    with path.open("w", encoding="utf-8", buffering=IO_BUFFER) as handle:
        handle.write(text)


def json_file(path, value):
    _write_text(path, json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n")


def normalize_candidate_fields(candidate):
    row = asdict(candidate)
    row = {field: row[field] for field in CANDIDATE_FIELDS}
    row["alt"] = "." if row["alt"] is None else row["alt"]
    row["metadata"] = json.dumps(row["metadata"], sort_keys=True)
    return row


def read_candidates(path):
    seen = set()
    with path.open(encoding="utf-8-sig", newline="", buffering=IO_BUFFER) as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        required = set(CANDIDATE_FIELDS[:-2])
        if not required.issubset(reader.fieldnames or []):
            raise ValueError("candidate TSV is missing columns: " + ", ".join(sorted(required - set(reader.fieldnames or []))))
        for row in reader:
            metadata = json.loads(row.get("metadata") or "{}")
            if not isinstance(metadata, dict):
                raise ValueError(f"metadata must be a JSON object on line {reader.line_num}")
            key = row["id"]
            if not key or key in seen or None in row or any(row[field] is None for field in required):
                raise ValueError(f"empty, duplicate, or malformed candidate on line {reader.line_num}")
            seen.add(key)
            yield Candidate(id=key, chrom=row["chrom"], start=int(row["start"]), ref=row["ref"].upper(),
                            alt=None if row["alt"] == "." else row["alt"].upper(),
                            kind=row["kind"], transcript=row["transcript"], strand=row.get("strand") or "+",
                            metadata=metadata)


def config_path(requested):
    if requested is not None:
        return requested
    repo_config = Path(__file__).resolve().parents[2] / "config" / "defaults.toml"
    installed_config = Path(sys.prefix) / "share" / "frametrace" / "defaults.toml"
    for path in (repo_config, installed_config):
        if path.is_file():
            return path
    raise ValueError("could not find defaults.toml; pass --config")


def build_manifest(out, assets):
    rows = [{"role": role, "path": str(path.resolve()), "bytes": path.stat().st_size, "sha256": sha256(path)}
            for role, path in assets]
    tsv(out / "INPUT_MANIFEST.tsv", ("role", "path", "bytes", "sha256"), rows)


def finish(out, assets, parameters, log, *, announce=True):
    build_manifest(out, assets)
    json_file(out / "PARAMETERS.json", parameters)
    _write_text(out / "run.log", log + "\n")
    files = sorted(path for path in out.iterdir() if path.is_file() and path.name != "SHA256SUMS.txt")
    _write_text(out / "SHA256SUMS.txt", "".join(f"{sha256(path)}  {path.name}\n" for path in files))
    if announce:
        print(log)


def base_parameters(args):
    import pysam

    return {"command": args.command, "frametrace": __version__,
            "python": platform.python_version(), "pysam": pysam.__version__}


def reference_assets(args):
    index = args.fasta_index or Path(str(args.fasta) + ".fai")
    if not index.is_file() or not index.stat().st_size:
        raise ValueError(f"expected an existing, nonempty FASTA index: {index}")
    return index, [("reference_fasta", args.fasta), ("reference_fasta_index", index)]


def as_platform_pairs(values, kind):
    platforms = {}
    for item in values:
        name, sep, value = item.partition("=")
        if not sep or name not in PLATFORMS or not value or name in platforms:
            raise ValueError(f"{kind} requires unique PLATFORM=VALUE entries from {', '.join(PLATFORMS)}")
        platforms[name] = value
    return platforms


def check_reference(candidate, fasta):
    if (candidate.kind not in ("frameshift", "ptc") or candidate.start < 0
            or candidate.strand not in ("+", "-") or not candidate.transcript):
        raise ValueError(f"invalid kind, coordinate, strand or transcript for {candidate.id}")
    end = candidate.start + len(candidate.ref)
    if (candidate.chrom not in fasta.references
            or candidate.start > fasta.get_reference_length(candidate.chrom)
            or end > fasta.get_reference_length(candidate.chrom)
            or fasta.fetch(candidate.chrom, candidate.start, end).upper() != candidate.ref):
        raise ValueError(f"candidate {candidate.id} REF does not match the FASTA")
    if candidate.alt is not None and (
        candidate.ref == candidate.alt or any(base not in "ACGT" for base in candidate.alt)
        or (candidate.kind == "frameshift" and (len(candidate.ref) - len(candidate.alt)) % 3 == 0)
    ):
        raise ValueError(f"candidate {candidate.id} ALT must describe a distinct restoring allele")


def bam_index(path):
    indexes = (Path(str(path) + ".bai"), path.with_suffix(".bai"),
               Path(str(path) + ".csi"), path.with_suffix(".csi"))
    return next((index for index in indexes if index.is_file()), None)


def _strips_competition(program, options):
    """Detect recorded filtering even when some primary records still carry tags."""
    if re.search(r"(?<!\S)(?:--secondary(?:=|\s+)no|-N(?:=|\s+)?0+)(?!\S)", options):
        return True
    if program.startswith("bwa") and re.search(r"(?<!\S)-h\s*0(?:,0)?(?!\S)", options):
        return True
    if program != "samtools":
        return False
    args = shlex.split(options)
    for i, arg in enumerate(args):
        value = args[i+1] if i+1 < len(args) else ""
        if arg.startswith("-F") or arg.split("=")[0] in ("--excl-flags", "--exclude-flags"):
            flags = (arg[2:] or value) if arg.startswith("-F") else (arg.split("=", 1)[1] if "=" in arg else value)
            if "SECONDARY" in flags.upper() or (flags.lower().startswith("0x") or flags.isdigit()) and int(flags, 0) & 256:
                return True
        if arg.startswith("-x") or arg.split("=")[0] == "--remove-tag":
            removed = (arg[2:] or value) if arg.startswith("-x") else (arg.split("=", 1)[1] if "=" in arg else value)
            if set(removed.split(",")) & {"AS", "XS", "XA", "s1", "s2"}:
                return True
    return False


def check_alignment(bam, fasta, candidates, platform=None, *, reference_md5=None):
    refs = dict(zip(bam.references, bam.lengths))
    reference = dict(zip(fasta.references, fasta.lengths))
    header = bam.header.to_dict()
    short_reads = platform in {"illumina_wgs", "illumina_rnaseq"}
    if (not refs or len(refs) != len(bam.references) or any(reference.get(key) != value for key, value in refs.items())
            or (short_reads and refs != reference)):
        raise ValueError(f"BAM @SQ disagrees with FASTA: {bam.filename!r}")
    if header.get("HD", {}).get("SO", None if short_reads else "coordinate") != "coordinate":
        raise ValueError(f"BAM is not declared coordinate-sorted: {bam.filename!r}")
    if short_reads:
        if not bam.check_index():
            raise ValueError("Illumina evidence requires a valid BAI or CSI index")
        if len({rg["SM"] for rg in header.get("RG", []) if rg.get("SM")}) > 1:
            raise ValueError("Illumina BAM contains multiple sample names")
    for program in header.get("PG", []):
        tool = program.get("PN", program.get("ID", "")).split(".")[0].split("/")[-1].lower()
        options = program.get("CL", "")
        if (tool == "minimap2" or platform == "illumina_wgs") and _strips_competition(tool, options):
            raise ValueError(f"BAM records disabled/filtered competition; retain competing alignments: {bam.filename!r}")
    by_name = {entry["SN"]: entry["M5"] for entry in header.get("SQ", []) if "M5" in entry}
    # Cache the FASTA digest only within this audit. Each BAM still has to match.
    if reference_md5 is None:
        reference_md5 = {}
    for chrom in sorted((set(refs) if short_reads else {c.chrom for c in candidates}) & by_name.keys()):
        if chrom not in reference_md5:
            digest = hashlib.md5(usedforsecurity=False)
            for start in range(0, reference[chrom], 1_000_000):
                end = min(start + 1_000_000, reference[chrom])
                digest.update(fasta.fetch(chrom, start, end).upper().encode("ascii"))
            reference_md5[chrom] = digest.hexdigest()
        if reference_md5[chrom] != by_name[chrom].lower():
            raise ValueError(f"BAM @SQ M5 disagrees with FASTA for {chrom}: {bam.filename!r}")
    if any(candidate.chrom not in refs for candidate in candidates):
        raise ValueError(f"BAM @SQ is missing one or more candidate contigs: {bam.filename!r}")
    return {"sq_sequences": len(refs), "full_reference_dictionary": refs == reference,
            "sq_m5_present": len(by_name), "coordinate_order": header.get("HD", {}).get("SO")}


def run_scan(args):
    import pysam

    index, assets = reference_assets(args)
    with pysam.FastaFile(str(args.fasta), filepath_index=str(index)) as fasta:
        rows, unresolved = scan_candidates(args.gff, fasta, translation_table=args.translation_table)
    unresolved = [
        {("reason_code" if key == "reason" else key): value for key, value in record.items()}
        for record in unresolved
    ]
    args.out_dir.mkdir(parents=True)
    tsv(args.out_dir / "candidates.tsv", CANDIDATE_FIELDS, map(normalize_candidate_fields, rows))
    json_file(args.out_dir / "scan_unlocalized.json", unresolved)
    fields = sorted(set().union(*(record.keys() for record in unresolved))) if unresolved else ("reason_code",)
    tsv(args.out_dir / "scan_unlocalized.tsv", fields, [
        {key: json.dumps(value, sort_keys=True) if isinstance(value, (list, tuple, dict)) else value
         for key, value in record.items()} for record in unresolved])
    finish(args.out_dir, [*assets, ("annotation", args.gff)],
           {**base_parameters(args), "translation_table": args.translation_table},
           f"scan: {len(rows)} localized candidates; {len(unresolved)} unlocalized records")


def _audit_rows(candidates, fasta, handles, config, depths):
    for candidate in candidates:
        evidence = [collect_evidence(candidate, fasta, bam, name, config, depths.get(name))
                    for name, bam in handles.items()]
        call = classify(evidence, any(item.homopolymer for item in evidence), config,
                        event_is_indel=any(item.homopolymer_indel for item in evidence))
        yield {**asdict(candidate), **asdict(call),
               "homopolymer_length": max(item.homopolymer_length for item in evidence),
               "platform_evidence": {item.platform: evidence_dict(item) for item in evidence}}


@contextmanager
def _audit_output(out):
    """Only publish the complete directory after closing inputs and hashing all reports."""
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent, prefix=".frametrace-") as tmp:
        staging = Path(tmp) / "audit"
        staging.mkdir()
        yield staging
        if out.exists() or out.is_symlink():
            raise FileExistsError(f"output directory already exists: {out}")
        staging.rename(out)


def _write_audit(out, rows):
    """Stream both reports in input order into the staging directory."""
    fields = (*CANDIDATE_FIELDS, "label", "reason_code", "subtype", "homopolymer_length",
              "details", "platform_evidence")
    table, report = out / "audit.tsv", out / "audit.json"
    with (
        table.open("x", encoding="utf-8", newline="", buffering=IO_BUFFER) as handle,
        report.open("x", encoding="utf-8", buffering=IO_BUFFER) as stream,
    ):
        writer = _tsv_writer(handle, fields)
        stream.write("[")
        first = True
        for row in rows:
            writer.writerow({
                key: json.dumps(value, sort_keys=True, allow_nan=False) if isinstance(value, dict)
                else "." if key == "alt" and value is None else value
                for key, value in row.items() if key in fields
            })
            # Match json.dumps(rows, indent=2) byte for byte, including the empty array.
            encoded = json.dumps(row, indent=2, sort_keys=True, allow_nan=False)
            stream.write("\n  " if first else ",\n  ")
            stream.write(encoded.replace("\n", "\n  "))
            first = False
        stream.write("]\n" if first else "\n]\n")


def run_audit(args):
    import pysam

    index, assets = reference_assets(args)
    config_file = config_path(args.config)
    with config_file.open("rb", buffering=IO_BUFFER) as handle:
        config = tomllib.load(handle)
    candidates = list(read_candidates(args.candidates))
    bams = as_platform_pairs(args.bam, "--bam")
    paths = [Path(value) for value in bams.values()]
    if any(p.samefile(previous) for i, p in enumerate(paths) for previous in paths[:i]):
        raise ValueError("Independent platforms cannot reuse the same BAM")
    if config["thresholds"].get("ont_long_hp_policy") not in ("require_agreement", "conflict_veto_only"):
        raise ValueError("Expected a v2 configuration with a valid thresholds.ont_long_hp_policy")
    if any(name not in config["thresholds"] or "max_noisy_fraction" not in config["thresholds"][name]
           for name in bams):
        raise ValueError("Missing platform-specific noise limit")
    depths = {name: float(value) for name, value in as_platform_pairs(args.baseline_depth, "--baseline-depth").items()}
    if any(name not in bams or not 0 < depth < float("inf") for name, depth in depths.items()):
        raise ValueError("baseline depths must be positive finite numbers for requested platforms")
    log = f"audit: {len(candidates)} candidate rows; platforms {', '.join(sorted(bams))}"
    with _audit_output(args.out_dir) as staging:
        with ExitStack() as stack:
            fasta = stack.enter_context(pysam.FastaFile(str(args.fasta), filepath_index=str(index)))
            for candidate in candidates:
                check_reference(candidate, fasta)
            handles, checks, reference_md5 = {}, {}, {}
            for name, filename in sorted(bams.items()):
                bam_path = Path(filename)
                idx = bam_index(bam_path)
                if idx is None:
                    raise ValueError(f"no BAI or CSI found for {filename}")
                handle = stack.enter_context(pysam.AlignmentFile(str(bam_path), "rb", require_index=True,
                                                                  index_filename=str(idx)))
                checks[name] = check_alignment(handle, fasta, candidates, name, reference_md5=reference_md5)
                handles[name] = handle
                assets.extend(((f"{name}_bam", bam_path), (f"{name}_bam_index", idx)))
            _write_audit(staging, _audit_rows(candidates, fasta, handles, config, depths))
        finish(staging, [*assets, ("candidates", args.candidates), ("threshold_config", config_file)],
               {**base_parameters(args), "thresholds": config, "baseline_depth": depths, "alignment_checks": checks},
               log, announce=False)
    print(log)


def run_benchmark(args):
    summary, sites, matrix = score.evaluate(args.truth, args.predictions)
    args.out_dir.mkdir(parents=True)
    json_file(args.out_dir / "metrics.json", summary)
    tsv(args.out_dir / "site_scores.tsv", ("id", "expected_label", "predicted_label", "reason_code", "status"), sites)
    tsv(args.out_dir / "confusion.tsv", ("expected_label", "predicted_label", "count"), matrix)
    finish(args.out_dir, [("truth", args.truth), ("predictions", args.predictions),
                         ("independent_scorer", Path(score.__file__))],
           {**base_parameters(args), "allow_scan_misses": args.allow_scan_misses},
           f"benchmark: {len(sites)} rows; {summary['missing_predictions']} truth sites without predictions")
    return 2 if summary["missing_predictions"] and not args.allow_scan_misses else 0


def parser():
    cli = argparse.ArgumentParser(prog="frametrace")
    cli.add_argument("--version", action="version", version=f"FrameTrace {__version__}")
    subcommands = cli.add_subparsers(required=True, dest="command")
    for name, action in (("scan", run_scan), ("audit", run_audit), ("benchmark", run_benchmark)):
        cmd = subcommands.add_parser(name, help=action.__name__.replace("run_", ""))
        cmd.add_argument("--out-dir", required=True, type=Path, help="new directory for the complete run")
        cmd.set_defaults(action=action)
        if name in ("scan", "audit"):
            cmd.add_argument("--fasta", required=True, type=Path)
            cmd.add_argument("--fasta-index", type=Path)
        if name == "scan":
            cmd.add_argument("--gff", required=True, type=Path)
            cmd.add_argument("--translation-table", default=1, type=int)
        elif name == "audit":
            cmd.add_argument("--candidates", required=True, type=Path)
            cmd.add_argument("--bam", required=True, action="append", metavar="PLATFORM=PATH",
                             help="one indexed BAM per platform, repeat for " + ", ".join(PLATFORMS))
            cmd.add_argument("--baseline-depth", action="append", default=[], metavar="PLATFORM=DEPTH")
            cmd.add_argument("--config", type=Path)
        else:
            cmd.add_argument("--truth", required=True, type=Path)
            cmd.add_argument("--predictions", required=True, type=Path)
            cmd.add_argument("--allow-scan-misses", action="store_true",
                             help="retain and count missing scan predictions without failing")
    return cli


def main(argv=None):
    cli = parser()
    args = cli.parse_args(argv)
    if args.out_dir.exists():
        cli.error(f"output directory already exists: {args.out_dir}")
    try:
        import pysam
    except ImportError as error:
        cli.error(f"pysam>=0.22 is required to run {args.command}: {error}")
    try:
        return args.action(args) or 0
    except (OSError, ValueError, KeyError, pysam.SamtoolsError) as error:
        cli.exit(2, f"frametrace: {error}\n")
