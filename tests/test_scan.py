from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from frametrace.scan import reverse_complement, scan_candidates, translate_codon


class MemoryReference:
    def __init__(self, sequence):
        self.sequence = sequence

    def fetch(self, chrom, start, end):
        if chrom != "chr1":
            raise KeyError(chrom)
        return self.sequence[start:end]


class ScanTest(unittest.TestCase):
    def scan(self, sequence, rows):
        with TemporaryDirectory() as directory:
            gff = Path(directory) / "input.gff3"
            gff.write_text("##gff-version 3\n" + "\n".join(rows) + "\n", encoding="utf-8")
            return scan_candidates(gff, MemoryReference(sequence))

    def test_plain_internal_stop_and_terminal_stop_on_both_strands(self):
        sequence = "ATGTAATTCTGA"
        for strand, genome, start, ref, codon_positions in (
            ("+", sequence, 3, "TAA", [3, 4, 5]),
            ("-", reverse_complement(sequence), 6, "TTA", [8, 7, 6]),
        ):
            with self.subTest(strand=strand):
                candidates, unresolved = self.scan(genome, [
                    f"chr1\tx\tmRNA\t1\t12\t.\t{strand}\t.\tID=tx",
                    f"chr1\tx\tCDS\t1\t12\t.\t{strand}\t0\tParent=tx",
                ])
                self.assertFalse(unresolved)
                self.assertEqual(len(candidates), 1)
                stop = candidates[0]
                self.assertEqual((stop.start, stop.ref, stop.alt, stop.kind, stop.transcript),
                                 (start, ref, None, "ptc", "tx"))
                self.assertEqual(stop.metadata["codon_positions"], codon_positions)

    def test_plain_spliced_stop_preserves_all_three_bases_as_unlocalized(self):
        candidates, unresolved = self.scan("ATGTGTAGAACTGTGA", [
            "chr1\tx\tmRNA\t1\t16\t.\t+\t.\tID=tx",
            "chr1\tx\tCDS\t1\t4\t.\t+\t0\tParent=tx",
            "chr1\tx\tCDS\t9\t16\t.\t+\t2\tParent=tx",
        ])
        self.assertFalse(candidates)
        self.assertEqual(len(unresolved), 1)
        self.assertEqual(unresolved[0]["reason"], "splice_junction_codon")
        self.assertEqual(unresolved[0]["codon_positions"], [3, 8, 9])

    def test_plain_reverse_spliced_phase_preserves_downstream_internal_stop(self):
        sequence = reverse_complement("ATGAGTAGAATGATTCTAA")
        candidates, unresolved = self.scan(sequence, [
            "chr1\tx\tmRNA\t1\t19\t.\t-\t.\tID=tx",
            "chr1\tx\tCDS\t1\t11\t.\t-\t2\tParent=tx",
            "chr1\tx\tCDS\t16\t19\t.\t-\t0\tParent=tx",
        ])
        self.assertFalse(unresolved)
        self.assertEqual([(c.start, c.ref, c.strand) for c in candidates], [(6, "TCA", "-")])

    def test_plain_phase_inconsistency_is_not_an_exact_frameshift(self):
        candidates, unresolved = self.scan("ATGAACCCGTTCTAA", [
            "chr1\tx\tmRNA\t1\t15\t.\t+\t.\tID=tx",
            "chr1\tx\tCDS\t1\t4\t.\t+\t0\tParent=tx",
            "chr1\tx\tCDS\t9\t15\t.\t+\t1\tParent=tx",
        ])
        self.assertFalse(candidates)
        self.assertEqual(unresolved[0]["reason"], "phase_does_not_localize_event")

    def test_miniprot_locates_frameshifts_and_stop_on_both_strands(self):
        coding = "ATGATAGCCCACGGC"
        for strand in ("+", "-"):
            with self.subTest(strand=strand):
                sequence = coding if strand == "+" else reverse_complement(coding)
                candidates, unresolved = self.scan(sequence, [
                    f"##PAF\tpep\t5\t0\t5\t{strand}\tchr1\t15\t0\t15\t9\t15\t0"
                    "\tfs:i:2\tst:i:1\tcg:Z:1M1F2M2G1M\tcs:Z::1-a*tagK:1*acT:1",
                    f"chr1\tminiprot\tmRNA\t1\t15\t.\t{strand}\t.\tID=mp;Frameshift=2;StopCodon=1;Target=pep 1 5",
                    f"chr1\tminiprot\tCDS\t1\t15\t.\t{strand}\t0\tParent=mp",
                ])
                self.assertFalse(unresolved)
                self.assertEqual(len(candidates), 3)
                by_type = {c.metadata.get("protein_cigar_op", c.kind): c for c in candidates}
                if strand == "+":
                    self.assertEqual([(by_type[k].start, by_type[k].ref) for k in ("F", "ptc", "G")],
                                     [(3, "A"), (4, "TAG"), (10, "AC")])
                else:
                    self.assertEqual([(by_type[k].start, by_type[k].ref) for k in ("F", "ptc", "G")],
                                     [(11, "T"), (8, "CTA"), (3, "GT")])
                self.assertEqual(by_type["F"].alt, "")
                self.assertIsNone(by_type["G"].alt)
                self.assertEqual(by_type["G"].metadata["coding_fragment"], "AC")
                self.assertEqual(by_type["G"].metadata["expected_amino_acid"], "T")
                self.assertEqual(by_type["G"].metadata["missing_base_count"], 1)
                self.assertEqual(by_type["G"].metadata["insertion_breakpoints"],
                                 list(range(by_type["G"].start, by_type["G"].start + 3)))
                self.assertEqual(by_type["ptc"].metadata["expected_amino_acid"], "K")

    def test_miniprot_one_base_short_codon_requires_consistent_cs(self):
        for diff, amino_acid in ((":1*gW:1", "W"), (":1*aW:1", None), (":1*gX:1", None), ("", None)):
            with self.subTest(diff=diff):
                candidates, unresolved = self.scan("ATGGCCC", [
                    "##PAF\tpep\t3\t0\t3\t+\tchr1\t7\t0\t7\t6\t7\t0\tfs:i:1\tcg:Z:1M1G1M"
                    f"\tcs:Z:{diff}",
                    "chr1\tminiprot\tmRNA\t1\t7\t.\t+\t.\tID=mp;Frameshift=1;Target=pep 1 3",
                ])
                self.assertFalse(unresolved)
                candidate, = candidates
                self.assertEqual((candidate.start, candidate.ref, candidate.alt), (3, "G", None))
                self.assertEqual(candidate.metadata["expected_amino_acid"], amino_acid)
                self.assertEqual(candidate.metadata["missing_base_count"], 2)
                self.assertEqual(candidate.metadata["insertion_breakpoints"], [3, 4])

    def test_miniprot_u_and_v_advance_through_spliced_stop(self):
        for sequence, cg, cs, positions in (
            ("ATGTGTAGAACTC", "1M7U1M", ":1*tK~gt4ag-aa:1", [3, 8, 9]),
            ("ATGTAGTAGACTC", "1M7V1M", ":1*taK~gt4ag-a:1", [3, 4, 9]),
        ):
            with self.subTest(cigar=cg):
                candidates, unresolved = self.scan(sequence, [
                    f"##PAF\tpep\t3\t0\t3\t+\tchr1\t13\t0\t13\t6\t9\t0\tst:i:1\tcg:Z:{cg}\tcs:Z:{cs}",
                    "chr1\tminiprot\tmRNA\t1\t13\t.\t+\t.\tID=mp;StopCodon=1;Target=pep 1 3",
                ])
                self.assertFalse(candidates)
                self.assertEqual(len(unresolved), 1)
                self.assertEqual(unresolved[0]["reason"], "splice_junction_codon")
                self.assertEqual(unresolved[0]["codon_positions"], positions)
                self.assertEqual(unresolved[0]["expected_amino_acid"], "K")

    def test_miniprot_summary_counts_preserved_without_paf(self):
        candidates, unresolved = self.scan("ATGTAGCCC", [
            "chr1\tminiprot\tmRNA\t1\t9\t.\t+\t.\tID=mp;Frameshift=2;StopCodon=1;Target=pep 1 3",
            "chr1\tminiprot\tCDS\t1\t9\t.\t+\t0\tParent=mp",
        ])
        self.assertFalse(candidates)
        self.assertEqual([(item["kind"], item["count"]) for item in unresolved],
                         [("frameshift", 2), ("ptc", 1)])

    def test_explicit_frameshift_with_unknown_restorative_allele(self):
        candidates, unresolved = self.scan("ATGAACCCGTTCTAA", [
            "chr1\tx\tframeshift_variant\t5\t5\t.\t+\t.\tID=variant;Parent=tx",
        ])
        self.assertFalse(unresolved)
        self.assertEqual((candidates[0].start, candidates[0].ref, candidates[0].alt), (4, "A", None))

    def test_standard_translation_distinguishes_ambiguity(self):
        self.assertEqual(translate_codon("atg"), "M")
        self.assertEqual(translate_codon("TGA"), "*")
        self.assertIsNone(translate_codon("TGN"))


if __name__ == "__main__":
    unittest.main()
