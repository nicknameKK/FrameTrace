import tempfile
import unittest
from pathlib import Path

from frametrace.score import evaluate


class ScoreTest(unittest.TestCase):
    def test_abstained_lof_and_scan_miss_kept_in_denominator(self):
        with tempfile.TemporaryDirectory() as directory:
            truth = Path(directory) / "truth.tsv"
            audit = Path(directory) / "audit.tsv"
            truth.write_text("id\texpected_label\n"
                             "a\tCONFIRMED_TRUE_LOF\n"
                             "b\tHETEROZYGOUS_LOF\n"
                             "c\tHETEROZYGOUS_LOF\n"
                             "d\tASSEMBLY_POLISHING_ERROR\n"
                             "e\t\n", encoding="utf-8")
            audit.write_text("id\tlabel\treason_code\n"
                             "a\tASSEMBLY_POLISHING_ERROR\tEXACT_RESCUE_SUPPORTED\n"
                             "b\tINSUFFICIENT_EVIDENCE_UNRESOLVED\tLOW_EFFECTIVE_DEPTH\n"
                             "d\tASSEMBLY_POLISHING_ERROR\tEXACT_RESCUE_SUPPORTED\n"
                             "e\tPLATFORM_DISCORDANT_UNRESOLVED\tPLATFORM_CALL_CONFLICT\n", encoding="utf-8")
            metrics, sites, _ = evaluate(truth, audit)
        self.assertEqual(metrics["false_error_rate"]["numerator"], 1)
        self.assertEqual(metrics["false_error_rate"]["denominator"], 3)
        self.assertEqual(metrics["abstention_rate"]["numerator"], 2)
        self.assertEqual(metrics["abstention_rate"]["denominator"], 4)
        self.assertEqual(metrics["abstention_rate_by_truth"]["HETEROZYGOUS_LOF"]["numerator"], 1)
        self.assertEqual(metrics["abstention_rate_by_truth"]["HETEROZYGOUS_LOF"]["denominator"], 1)
        self.assertIsNone(metrics["abstention_rate_by_truth"]["PLATFORM_DISCORDANT_UNRESOLVED"]["rate"])
        self.assertEqual(metrics["missing_predictions"], 1)
        self.assertEqual(sites[2]["status"], "MISSING_PREDICTION")

    def test_absent_lof_truth_reports_unavailable_rate(self):
        with tempfile.TemporaryDirectory() as directory:
            truth = Path(directory) / "truth.tsv"
            audit = Path(directory) / "audit.tsv"
            truth.write_text("id\texpected_label\na\t\n", encoding="utf-8")
            audit.write_text("id\tlabel\na\tASSEMBLY_POLISHING_ERROR\n", encoding="utf-8")
            metrics, _, _ = evaluate(truth, audit)
        self.assertIsNone(metrics["false_error_rate"]["rate"])
        self.assertEqual(metrics["false_error_rate"]["denominator"], 0)
