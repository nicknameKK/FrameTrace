"""Audit report compatibility and per-run reference checks with synthetic inputs."""
import csv
from contextlib import contextmanager, nullcontext, redirect_stderr, redirect_stdout
import hashlib
from io import StringIO
import json
import os
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import Mock, call, patch

from frametrace.cli import CANDIDATE_FIELDS, _audit_output, _write_audit, check_alignment, main, run_audit, tsv


class CliDependencyTest(unittest.TestCase):
    @patch.dict(sys.modules, {"pysam": None})
    def test_help_and_version_work_without_pysam(self):
        for argv in (["--help"], ["--version"], ["audit", "--help"]):
            with redirect_stdout(StringIO()) as output, self.assertRaises(SystemExit) as caught:
                main(argv)
            self.assertEqual(caught.exception.code, 0)
            self.assertIn("frametrace", output.getvalue().lower())
        with TemporaryDirectory() as temp, redirect_stderr(StringIO()) as error, self.assertRaises(SystemExit) as caught:
            main(["scan", "--fasta", "ref.fa", "--gff", "models.gff", "--out-dir", str(Path(temp) / "out")])
        self.assertEqual(caught.exception.code, 2)
        self.assertIn("pysam>=0.22 is required", error.getvalue())


class AuditWriterTest(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.out = Path(temp.name) / "audit"

    def test_empty_and_streamed_rows_match_original_formats(self):
        row = dict(id="候选\t1", chrom="chr", start=1, ref="C", alt=None, kind="frameshift",
                   transcript="tx", strand="+", metadata={"note": "a\nb"}, label="label",
                   reason_code="reason", subtype=None, homopolymer_length=2,
                   details={"z": False, "a": [1, None]}, platform_evidence={"hifi": {"counts": (1, 2)}})
        expected = [row, {**row, "id": "second", "alt": ""}]
        fields = (*CANDIDATE_FIELDS, "label", "reason_code", "subtype", "homopolymer_length",
                  "details", "platform_evidence")

        def rows(records):
            # Reuse one dictionary to detect a writer that buffers references to rows.
            buffer = {}
            for record in records:
                buffer.update(record)
                yield buffer

        for records in ([], expected[:1], expected):
            out = self.out / str(len(records))
            with _audit_output(out) as staging:
                _write_audit(staging, rows(records))
            encoded = json.dumps(records, indent=2, sort_keys=True, allow_nan=False) + "\n"
            self.assertEqual((out / "audit.json").read_bytes(), encoded.replace("\n", os.linesep).encode())
            self.assertNotIn(b"\r", (out / "audit.tsv").read_bytes())
            with (out / "audit.tsv").open(encoding="utf-8", newline="") as handle:
                table = csv.DictReader(handle, delimiter="\t")
                self.assertEqual(table.fieldnames, list(fields))
                actual = list(table)
            self.assertEqual(len(actual), len(records))
            for observed, record in zip(actual, records):
                self.assertEqual(observed["id"], record["id"])
                self.assertEqual(observed["alt"], "." if record["alt"] is None else "")
                for key in ("metadata", "details", "platform_evidence"):
                    self.assertEqual(observed[key], json.dumps(record[key], sort_keys=True))

    def test_late_errors_leave_no_reports(self):
        def failed():
            yield {"id": "first"}
            raise ValueError("evidence unavailable")

        for rows in (failed(), [{"id": "first"}, {"details": {"rate": float("nan")}}]):
            with self.assertRaises(ValueError), _audit_output(self.out) as staging:
                _write_audit(staging, rows)
            self.assertEqual(list(self.out.parent.iterdir()), [])

    def test_existing_output_is_preserved(self):
        target = self.out / "audit.json"
        with self.assertRaises(FileExistsError), _audit_output(self.out) as staging:
            _write_audit(staging, [])
            # An independent run claimed the output name during the audit.
            self.out.mkdir()
            target.write_bytes(b"existing")
        self.assertEqual(target.read_bytes(), b"existing")

    def test_close_hash_and_publish_errors_cannot_leave_a_successful_run(self):
        root = self.out.parent
        for name in ("ref.fa", "ref.fa.fai", "test.bam", "test.bam.bai"):
            (root / name).write_bytes(b"mock")
        args = SimpleNamespace(command="audit", fasta=root / "ref.fa", fasta_index=None, config=None,
                               candidates=root / "sites.tsv", bam=[f"hifi={root / 'test.bam'}"],
                               baseline_depth=[], out_dir=self.out)
        tsv(args.candidates, CANDIDATE_FIELDS, [])
        original = set(root.iterdir())
        fasta = SimpleNamespace(references=["chr"], lengths=[1])
        bam = SimpleNamespace(references=["chr"], lengths=[1], header=SimpleNamespace(to_dict=lambda: {}))
        @contextmanager
        def failed_close():
            yield bam
            raise OSError("close")

        pysam = SimpleNamespace(__version__="test", FastaFile=Mock(return_value=nullcontext(fasta)),
                                AlignmentFile=Mock(return_value=nullcontext(bam)))
        with patch.dict(sys.modules, {"pysam": pysam}):
            for reason, failure in (("close", patch.object(pysam, "AlignmentFile", return_value=failed_close())),
                                    ("hash", patch("frametrace.cli.sha256", side_effect=OSError("hash"))),
                                    ("rename", patch.object(Path, "rename", side_effect=OSError("rename")))):
                with failure, redirect_stdout(StringIO()) as output, self.assertRaisesRegex(OSError, reason):
                    run_audit(args)
                self.assertEqual(output.getvalue(), "")
                self.assertEqual(set(root.iterdir()), original)
            with redirect_stdout(StringIO()) as output:
                run_audit(args)
        self.assertEqual(output.getvalue(), "audit: 0 candidate rows; platforms hifi\n")
        self.assertEqual({p.name for p in self.out.iterdir()},
                         {"audit.tsv", "audit.json", "INPUT_MANIFEST.tsv", "PARAMETERS.json", "run.log", "SHA256SUMS.txt"})


class ReferenceCheckTest(unittest.TestCase):
    def test_reuse_only_reference_digest_and_check_every_bam(self):
        sequences = {"chr": "acgt" * 250_001, "other": "tnc"}
        names = tuple(sequences)
        lengths = tuple(map(len, sequences.values()))
        fetch = Mock(side_effect=lambda chrom, start, end: sequences[chrom][start:end])
        fasta = SimpleNamespace(references=names, lengths=lengths, fetch=fetch)
        sq = [{"SN": name, "LN": len(seq),
               "M5": hashlib.md5(seq.upper().encode(), usedforsecurity=False).hexdigest().upper()}
              for name, seq in sequences.items()]
        bam = SimpleNamespace(references=names, lengths=lengths, filename="test.bam", check_index=lambda: True,
                              header=SimpleNamespace(to_dict=lambda: {"HD": {"SO": "coordinate"}, "SQ": sq}))
        candidates = [SimpleNamespace(chrom="chr")]
        cache = {}
        for platform in ("hifi", "ont"):
            check_alignment(bam, fasta, candidates, platform, reference_md5=cache)
        self.assertEqual(fetch.call_args_list, [call("chr", 0, 1_000_000), call("chr", 1_000_000, 1_000_004)])
        check_alignment(bam, fasta, candidates, "illumina_wgs", reference_md5=cache)
        self.assertEqual(fetch.call_args_list[-1], call("other", 0, 3))
        sq[1]["M5"] = "0" * 32
        with self.assertRaisesRegex(ValueError, "M5 disagrees with FASTA for other"):
            check_alignment(bam, fasta, candidates, "illumina_rnaseq", reference_md5=cache)
        self.assertEqual(fetch.call_count, 3)
        # No digest can leak into a separate audit using the same sequence name.
        sequences["chr"] = "T" * lengths[0]
        with self.assertRaisesRegex(ValueError, "M5 disagrees with FASTA for chr"):
            check_alignment(bam, fasta, candidates, "hifi")
