"""Exercise local haplotype projection without requiring an HTSlib installation."""

from dataclasses import replace
from types import SimpleNamespace
import unittest

from frametrace.evidence import collect_evidence
from frametrace.scan import Candidate


def read(name, sequence, cigar, *, mapq=60, tags=None, qualities=None, reverse=False):
    tags = tags or {}
    return SimpleNamespace(
        query_name=name, query_sequence=sequence,
        query_qualities=[40] * len(sequence) if qualities is None else qualities,
        cigartuples=cigar, reference_start=0,
        reference_end=sum(length for op, length in cigar if op in (0, 2, 3, 7, 8)),
        mapping_quality=mapq, has_tag=tags.__contains__, get_tag=tags.__getitem__,
        is_reverse=reverse, is_duplicate=False, is_secondary=False, is_supplementary=False,
        is_unmapped=False, is_qcfail=False, is_read1=False, is_read2=False,
    )


def project(candidate, reference, reads, platform="hifi"):
    fasta = SimpleNamespace(fetch=lambda chrom, start, end: reference[start:end],
                            get_reference_length=lambda chrom: len(reference))
    bam = SimpleNamespace(fetch=lambda chrom, start, end: iter(reads))
    config = {"evidence": {"anchor_bp": 5, "max_anchor_edits": 1, "quality_flank_bp": 2,
                           "ont": {"max_anchor_edits": 2}}}
    return collect_evidence(candidate, fasta, bam, platform, config)


def g_candidate(start, ref, fragment, expected, strand="+"):
    return Candidate("G", "chr", start, ref, None, "frameshift", "tx", strand,
                     {"protein_cigar_op": "G", "missing_base_count": 3 - len(ref),
                      "coding_fragment": fragment, "expected_amino_acid": expected,
                      "insertion_breakpoints": list(range(start, start + len(ref) + 1))})


class TestReadEvidence(unittest.TestCase):
    def test_flank_edits_and_distal_quality(self):
        ref = "TGTCAGCTGT" + "C" + "ATAGTCGCGA"
        candidate = Candidate("F", "chr", 10, "C", "", "frameshift", "tx")
        allele = ref[:10] + ref[11:]
        snp = allele[:6] + "A" + allele[7:]
        two_snps = snp[:7] + "A" + snp[8:]
        rescue_cigar = [(0, 10), (2, 1), (0, 10)]
        distal_low = [40] * len(allele)
        distal_low[6] = 2
        proximal_low = distal_low.copy()
        proximal_low[9] = 2
        reads = [
            read("snp", snp, rescue_cigar, qualities=distal_low),
            read("two_snps", two_snps, rescue_cigar, reverse=True),
            read("proximal_low", snp, rescue_cigar, qualities=proximal_low),
            read("flank_del", allele[:6] + allele[7:], [(0, 6), (2, 1), (0, 3), (2, 1), (0, 10)]),
            read("overlapping_filters", ref, [(0, len(ref))], mapq=10, tags={"s1": 100, "s2": 98}),
        ]
        hifi = project(candidate, ref, reads)
        self.assertEqual(hifi.qualified_non_competing, 4)
        self.assertEqual(hifi.no_anchor, 1)
        self.assertEqual(hifi.counts["rescue"], (2, 0))
        self.assertEqual(hifi.counts["noisy"], (1, 0))
        ont = project(candidate, ref, reads, "ont")
        self.assertEqual(ont.no_anchor, 0)
        self.assertEqual(ont.counts["rescue"], (2, 1))

    def test_two_base_g_insertion_at_repeat_shifted_position(self):
        ref = "CGTGTG" + "AAAAAA" + "TCGATGG"
        candidate = g_candidate(8, "A", "A", "K")
        right_shifted = read("right", ref[:12] + "AA" + ref[12:], [(0, 12), (1, 2), (0, 7)])
        left_shifted = read("left", ref[:6] + "AA" + ref[6:], [(0, 6), (1, 2), (0, 13)], reverse=True)
        result = project(candidate, ref, [right_shifted, left_shifted])
        self.assertEqual((result.core_start, result.core_end), (6, 12))
        self.assertEqual(result.counts["rescue"], (1, 1))
        self.assertEqual(result.rescue_allele, "chr:6:->AA")
        self.assertEqual(result.homopolymer_length, 8)
        self.assertTrue(result.homopolymer_indel)

    def test_g_other_allele_tie_and_unknown_residue(self):
        ref = "CGTGTG" + "AAAAAA" + "TCGATGG"
        candidate = g_candidate(8, "A", "A", "K")
        reads = [read(str(i), ref[:9] + insertion + ref[9:], [(0, 9), (1, 2), (0, 10)])
                 for i, insertion in enumerate(("AA", "AG", "TT"))]
        result = project(candidate, ref, reads)
        self.assertIsNone(result.rescue_allele)
        self.assertEqual(result.counts["other"], (3, 0))
        self.assertEqual(len(result.rescue_allele_counts), 2)
        unknown = replace(candidate, metadata={**candidate.metadata, "expected_amino_acid": None})
        self.assertEqual(project(unknown, ref, reads).rescue_allele_counts, {})

    def test_one_base_g_rescue_uses_coding_strand(self):
        ref = "CGTGCG" + "TTTTTT" + "ACGATGG"
        candidate = g_candidate(8, "TT", "AA", "K", strand="-")
        reads = [read("match", ref[:12] + "T" + ref[12:], [(0, 12), (1, 1), (0, 7)]),
                 read("other", ref[:9] + "G" + ref[9:], [(0, 9), (1, 1), (0, 10)])]
        result = project(candidate, ref, reads)
        self.assertEqual(result.rescue_allele, "chr:6:->T")
        self.assertEqual(result.counts["rescue"], (1, 0))
        self.assertEqual(result.counts["other"], (1, 0))

    def test_ptc_homopolymer_requires_run_overlapping_substitution(self):
        candidate = Candidate("PTC", "chr", 10, "TGA", None, "ptc", "tx")
        unrelated = "CGTCAAAAAA" + "TGA" + "CTCGCGTA"
        real = "CGTCTCGTAA" + "TGA" + "AAAAACTG"
        for ref, hp_length in ((unrelated, 2), (real, 6)):
            with self.subTest(hp_length=hp_length):
                query = ref[:10] + "TGG" + ref[13:]
                eqx_cigar = [(7, 12), (8, 1), (7, len(ref) - 13)]
                result = project(candidate, ref, [read("TGG", query, eqx_cigar)])
                self.assertEqual(result.rescue_allele, "chr:12:A>G")
                self.assertEqual(result.homopolymer_length, hp_length)
                self.assertEqual(result.homopolymer, hp_length >= 5)
                self.assertFalse(result.homopolymer_indel)


if __name__ == "__main__":
    unittest.main()
