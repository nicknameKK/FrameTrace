"""Phase 2 synthetic safety patterns. No archived DNA or transcript inputs."""
from __future__ import annotations

import csv
import json
import os
from pathlib import Path
from tempfile import TemporaryDirectory
import tomllib
from types import SimpleNamespace
import unittest

try:
    import pysam
except ImportError:  # Exercise the same projection with in-memory alignments.
    pysam = None

from frametrace.evidence import collect_evidence, evidence_dict
from frametrace.scan import Candidate
from frametrace import triage as t


LEFT = "GATC" * 8 + "GAT"
RIGHT = "TCAG" * 8
SITE = len(LEFT)
RNA, WGS = "illumina_rnaseq", "illumina_wgs"
DEFAULTS = Path(__file__).resolve().parents[1] / "config/defaults.toml"
RG = [{"ID": "lane1", "LB": "alpha"}, {"ID": "lane2", "LB": "alpha"},
      {"ID": "lane3", "LB": "beta"}]


def candidate(ref="C", alt="", name="site"):
    return Candidate(name, "chr", SITE, ref, alt, "frameshift", "tx")


def record(name, seq, cigar=None, reverse=False, tags=None, mate=0, mq=60):
    tags = {"s1": 100, "s2": 10} if tags is None else tags
    cigar = cigar or [(0, len(seq))]
    return SimpleNamespace(
        query_name=name, query_sequence=seq, query_qualities=[40] * len(seq),
        cigartuples=cigar, reference_start=0, is_qcfail=False, is_unmapped=False,
        reference_end=sum(n for op, n in cigar if op in (0, 2, 3, 7, 8)),
        mapping_quality=mq, has_tag=tags.__contains__, get_tag=tags.__getitem__,
        is_duplicate=False, is_secondary=False, is_reverse=reverse, tags=tags,
        is_supplementary=False, is_read1=mate == 1, is_read2=mate == 2,
    )


def votes(c, n, restore=False, prefix="read", start=LEFT, end=RIGHT):
    mid = c.alt if restore else c.ref
    op = 1 if len(mid) > len(c.ref) else 2
    delta = abs(len(mid) - len(c.ref))
    cigar = [(0, len(start))]
    if delta:
        cigar.append((op, delta))
    cigar.append((0, min(len(mid), len(c.ref)) + len(end)))
    return [record(prefix + str(i), start + mid + end, cigar, bool(i % 2)) for i in range(n)]


def fixture_bam(folder, seq, reads, p):
    """Real coordinate-sorted BAM + BAI whenever pysam is installed."""
    from frametrace.cli import check_alignment
    fasta = folder / "ref.fa"
    fasta.write_text(">chr\n" + seq + "\n", encoding="ascii")
    pysam.faidx(str(fasta))
    path = folder / (p + ".bam")
    header = {"HD": {"VN": "1.6", "SO": "coordinate"},
              "SQ": [{"SN": "chr", "LN": len(seq)}], "RG": RG}
    with pysam.AlignmentFile(str(path), "wb", header=header) as bam:
        for r in reads:
            a = pysam.AlignedSegment(bam.header)
            a.query_name = r.query_name
            a.query_sequence = r.query_sequence
            a.query_qualities = r.query_qualities
            a.flag = (16 if r.is_reverse else 0) | (256 if r.is_secondary else 0)
            if r.is_read1 or r.is_read2:
                a.flag |= 1 | (64 if r.is_read1 else 128)
                a.next_reference_id, a.next_reference_start = 0, 0
            a.reference_id = 0
            a.reference_start = 0
            a.mapping_quality = r.mapping_quality
            a.cigartuples = r.cigartuples
            for k, v in r.tags.items():
                a.set_tag(k, v)
            bam.write(a)
    pysam.index(str(path))
    with pysam.FastaFile(str(fasta)) as fa, pysam.AlignmentFile(str(path)) as bam:
        check_alignment(bam, fa, [], p)
    return fasta, path


class Phase2Projection(unittest.TestCase):
    def setUp(self):
        self.cfg = tomllib.loads(DEFAULTS.read_text(encoding="utf8"))
        self.index = 0
        self.base = os.getenv("PHASE2_FIXTURES")
        self.inputs = {}
        if self.base:
            if pysam is None:
                self.fail("Retained fixtures require pysam")
            self.root = Path(self.base) / self._testMethodName
            self.root.mkdir(parents=True)
        else:
            temp = TemporaryDirectory()
            self.addCleanup(temp.cleanup)
            self.root = Path(temp.name)

    def observe(self, c, reads, p="hifi", ref=None):
        seq = ref or LEFT + c.ref + RIGHT
        fa = SimpleNamespace(fetch=lambda chrom, a, b: seq[a:b], get_reference_length=lambda chrom: len(seq))
        bam = SimpleNamespace(fetch=lambda *args: iter(reads), header={"RG": RG})
        if pysam is None:
            return collect_evidence(c, fa, bam, p, self.cfg)
        self.index += 1
        folder = self.root / f"{self.index:02}_{p}"
        folder.mkdir(parents=True)
        fasta, path = fixture_bam(folder, seq, reads, p)
        from frametrace.cli import CANDIDATE_FIELDS, normalize_candidate_fields, tsv
        tsv(folder / "candidates.tsv", CANDIDATE_FIELDS, [normalize_candidate_fields(c)])
        with pysam.FastaFile(str(fasta)) as fa, pysam.AlignmentFile(str(path)) as bam:
            try:
                e = collect_evidence(c, fa, bam, p, self.cfg)
            except ValueError as error:
                (folder / "rejection.txt").write_text(str(error) + "\n", encoding="utf8")
                raise
        self.inputs[id(e)] = folder.name
        (folder / "evidence.json").write_text(json.dumps(evidence_dict(e), indent=2) + "\n", encoding="utf8")
        return e

    def checked(self, expected, *ev):
        result = t.classify(list(ev), any(e.homopolymer for e in ev), self.cfg)
        if self.base:
            path = Path(self.base) / "case_results.tsv"
            with path.open("a", newline="", encoding="utf8") as stream:
                writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
                if stream.tell() == 0:
                    writer.writerow(("case", "inputs", "single_hifi_hp", "expected_label", "label",
                                     "reason_code", "policy_block", "passed", "details"))
                writer.writerow((self._testMethodName, ",".join(self.inputs[id(e)] for e in ev),
                                 self.cfg["thresholds"]["single_platform_hifi_allow_homopolymer"],
                                 expected, result.label, result.reason_code, result.details.get("policy_block", ""),
                                 int(result.label == expected), json.dumps(result.details, sort_keys=True)))
        self.assertEqual(result.label, expected)
        return result

    def test_linked_t_to_c_moves_deletion(self):
        c = candidate("CCCCC", "CCCC", "linked_snp")
        rescue = votes(c, 28, True)
        # An adjacent 1D permits the entire C5 run to appear as assembly.
        shifted = [record(f"linked{i}", LEFT + c.ref + RIGHT[1:],
                          [(7, SITE + 5), (2, 1), (7, len(RIGHT) - 1)], bool(i % 2)) for i in range(18)]
        e = self.observe(c, rescue + shifted)
        self.assertEqual(e.net_length_counts, {"-1": 46})
        self.assertEqual(e.local_ambiguous, 18)
        self.assertEqual(e.counts["lof"], (9, 9))  # retained for the safety veto
        call = self.checked(t.INSUFFICIENT_EVIDENCE_UNRESOLVED, e)
        self.assertEqual(call.details["policy_block"], "AMBIGUOUS_LOCAL_HAPLOTYPE")

    def test_stable_biallelic_A8_A9(self):
        c = candidate("A" * 9, "A" * 8, "biallelic_run")
        e = self.observe(c, votes(c, 23, True) + votes(c, 14, False, "assembly"))
        self.cfg["thresholds"]["single_platform_hifi_allow_homopolymer"] = True
        self.checked(t.HETEROZYGOUS_LOF, e)
        self.assertEqual(e.local_ambiguous, 0)
        self.checked(t.PLATFORM_DISCORDANT_UNRESOLVED, e, self.observe(c, votes(c, 40, True), "ont"))

    def test_upstream_ATCATC_in_frame_repeat(self):
        c = candidate("T" * 9, "T" * 7, "in_frame_repeat")
        left, right = LEFT[:-1] + "G", "C" + RIGHT[1:]
        shifted = [record(f"shift{i}", left[:-1] + "A" + "TCATCG" + "T" * 7 + right,
                          [(7, SITE - 1), (8, 1), (7, 1), (1, 4), (8, 1), (7, 7 + len(right))],
                          bool(i % 2)) for i in range(18)]
        e = self.observe(c, votes(c, 34, True, start=left, end=right) + shifted,
                         ref=left + c.ref + right)
        self.assertEqual(e.net_length_counts, {"-2": 34, "4": 18})
        self.assertEqual(e.local_haplotype_counts["COMPLEX_IN_FRAME_NEIGHBOR"], 18)
        call = self.checked(t.INSUFFICIENT_EVIDENCE_UNRESOLVED, e)
        self.assertEqual(call.details["policy_block"], "AMBIGUOUS_LOCAL_HAPLOTYPE")

    def test_displaced_ont_CC(self):
        c = candidate("", "CC", "platform_conflict")
        hi = self.observe(c, votes(c, 40, True))
        shifted = [record(f"shift{i}", LEFT[:-2] + "CC" + LEFT[-2] + "C" + RIGHT,
                          [(7, SITE - 2), (1, 2), (7, 1), (8, 1), (7, len(RIGHT))],
                          bool(i % 2)) for i in range(6)]
        on = self.observe(c, votes(c, 15, True) + shifted, "ont")
        self.assertEqual(on.net_length_counts, {"2": 21})
        self.assertEqual(on.local_ambiguous, 6)
        call = self.checked(t.PLATFORM_DISCORDANT_UNRESOLVED, hi, on)
        self.assertEqual(call.reason_code, "PLATFORM_CALL_CONFLICT")
        self.checked(t.INSUFFICIENT_EVIDENCE_UNRESOLVED, on)

    def test_WGS_scores_and_required_competition(self):
        c = candidate()
        seq = LEFT + c.ref + RIGHT
        def single(tags):
            return self.observe(c, [record("w", seq, tags=tags)], WGS)
        self.assertEqual(single({"AS": 100, "XS": 95}).competing, 1)
        self.assertEqual(single({"AS": 100, "XS": 94}).competing, 0)
        self.assertEqual(single({"AS": 100, "XA": "paralog,+25,40M,1;"}).competing, 1)
        self.assertEqual(single({"s1": 100, "s2": 95}).competing, 1)
        with self.assertRaisesRegex(ValueError, "competing alignment"):
            single({"AS": 100})
        pair = [record("q", seq, tags={"AS": score}) for score in (100, 95)]
        pair[1].is_secondary = True
        self.assertEqual(self.observe(c, pair, WGS).competing, 1)

    def test_RNA_library_NH_splice_and_NMD(self):
        c = candidate()
        seq = LEFT + c.ref + RIGHT
        rr = [record("q", seq, tags={"NH": 1, "RG": lane}, mq=255)
              for lane in ("lane1", "lane2", "lane3")]
        rr.append(record("multi", seq, tags={"NH": 2, "RG": "lane1"}))
        rr.append(record("skip", LEFT + RIGHT, [(0, SITE), (3, 1), (0, len(RIGHT))],
                         tags={"NH": 1, "RG": "lane1"}))
        rr.append(record("distal", seq[3:], [(3, 3), (0, len(seq) - 3)], tags={"NH": 1, "RG": "lane1"}))
        e = self.observe(c, rr, RNA)
        self.assertEqual((e.library_count, e.splice_skipped, e.nonunique, e.called_depth), (2, 1, 1, 3))
        dna = self.observe(c, votes(c, 22))
        self.checked(t.CONFIRMED_TRUE_LOF, dna, e)
        dna = self.observe(c, votes(c, 12) + votes(c, 12, True, "alt"))
        empty = self.observe(c, [], RNA)
        call = self.checked(t.HETEROZYGOUS_LOF, dna, empty)
        self.assertTrue(call.details["rna"]["nmd_or_allele_specific_expression_compatible"])

    def test_Illumina_overlap_conflicts_and_long_hp(self):
        c = candidate("C" * 8, "C" * 7)
        hi = self.observe(c, votes(c, 40, True))
        for p in (RNA, WGS):
            tags = {"AS": 98, "XS": 20} if p == WGS else {"NH": 1, "RG": "lane1"}
            rr = []
            for i, r in enumerate(votes(c, 21, True)):
                rr.append(record(r.query_name, r.query_sequence, r.cigartuples, r.is_reverse, tags, mate=1))
                if i == 20:
                    rr.append(record(r.query_name, LEFT + c.ref + RIGHT, reverse=not r.is_reverse, tags=tags, mate=2))
                else:
                    rr.append(record(r.query_name, r.query_sequence, r.cigartuples, not r.is_reverse, tags, mate=2))
            aux = self.observe(c, rr, p)
            self.assertEqual((aux.raw_anchored_depth, aux.called_depth, aux.mate_conflict), (21, 20, 1))
            self.assertEqual(aux.called_depth_by_strand, (10, 10))
            self.checked(t.ASSEMBLY_POLISHING_ERROR, hi, aux)

    def test_G_minimal_window_preserves_old_evidence(self):
        for fragment, insert, expected in (("GT", "C", "R"), ("G", "TG", "W")):
            left, right = LEFT[:-1] + "A", "C" + RIGHT[1:]
            c = Candidate("g", "chr", SITE, fragment, None, "frameshift", "tx", "+",
                          {"protein_cigar_op": "G", "missing_base_count": len(insert),
                           "insertion_breakpoints": list(range(SITE, SITE + len(fragment) + 1)),
                           "coding_fragment": fragment, "expected_amino_acid": expected})
            rr = [record(str(i), left + insert + fragment + right,
                         [(7, SITE), (1, len(insert)), (7, len(fragment + right))], bool(i % 2))
                  for i in range(40)]
            if len(fragment) == 2:
                # CGT -> CGC preserves arginine but fails the fragment's exact match.
                for r in rr[:8]:
                    r.query_sequence = left + insert + "GC" + right
            e = self.observe(c, rr, "ont", left + fragment + right)
            self.assertEqual((e.core_start, e.core_end), (SITE, SITE))
            self.assertEqual(e.window_status, "MINIMAL_G")
            self.assertEqual(e.counts["rescue"], (20, 20))
            before = evidence_dict(e)["original_window"]
            self.assertEqual(before["called_depth"], 40)
            self.assertEqual(sum(before["counts"]["rescue"]), 32 if len(fragment) == 2 else 40)
            hi = self.observe(c, rr, "hifi", left + fragment + right)
            self.checked(t.ASSEMBLY_POLISHING_ERROR, hi, e)

    def test_G_repair_cannot_conceal_a_linked_stop(self):
        left, right = LEFT[:-1] + "A", "C" + RIGHT[1:]
        for strand, fragment, sense, stop, offset in (("+", "GG", "TGG", "TAG", 0),
                                                      ("-", "CC", "CCA", "CTA", 2)):
            c = Candidate("new_stop", "chr", SITE, fragment, None, "frameshift", "tx", strand,
                          {"protein_cigar_op": "G", "missing_base_count": 1,
                           "insertion_breakpoints": [SITE, SITE + 1, SITE + 2],
                           "coding_fragment": "GG", "expected_amino_acid": "W"})
            rr = [record(str(i), left + (stop if i < 4 else sense) + right,
                         [(0, SITE + offset), (1, 1), (0, len(right) + 2 - offset)], bool(i % 2))
                  for i in range(40)]
            e = self.observe(c, rr, "hifi", left + fragment + right)
            self.assertEqual(e.window_status, "MINIMAL_G")
            self.assertEqual(e.counts["rescue"], (18, 18))
            self.assertEqual(e.counts["other"], (2, 2))
            self.assertEqual(e.local_haplotype_counts["G_LINKED_STOP"], 4)
            self.checked(t.INSUFFICIENT_EVIDENCE_UNRESOLVED, e)

    def test_G_original_bilateral_veto_survives_denominator_dilution(self):
        left, right = LEFT[:-1] + "A", "C" + RIGHT[1:]
        c = Candidate("dilution", "chr", SITE, "GT", None, "frameshift", "tx", "+",
                      {"protein_cigar_op": "G", "missing_base_count": 1,
                       "insertion_breakpoints": [SITE, SITE + 1, SITE + 2],
                       "coding_fragment": "GT", "expected_amino_acid": "R"})
        cigar = [(0, SITE), (1, 1), (0, len(right) + 2)]
        good = [record(str(i), left + "CGT" + right, cigar, bool(i % 2)) for i in range(114)]
        changed = right[:8] + "AA" + right[10:]
        self.assertEqual(sum(x != y for x, y in zip(right, changed)), 2)
        new = [record(f"new{i}", left + "CGT" + changed, cigar, bool(i % 2)) for i in range(12)]
        ref = left + c.ref + right
        lof = [record(f"lof{i}", ref, reverse=bool(i % 2)) for i in range(6)]
        hi = self.observe(c, good + new + lof, "hifi", ref)
        on = self.observe(c, good, "ont", ref)
        self.assertEqual((hi.original_window.called_depth, hi.called_depth), (120, 132))
        call = self.checked(t.INSUFFICIENT_EVIDENCE_UNRESOLVED, hi, on)
        self.assertFalse(call.details["platforms"]["hifi"]["lof_veto"])
        self.assertTrue(call.details["original_windows"]["hifi"]["lof_veto"])
        self.assertEqual(call.details["policy_block"], "BOTH_STRANDS_LOF_VETO")


if __name__ == "__main__":
    unittest.main()
