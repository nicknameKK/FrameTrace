"""Threshold boundary tests independent of BAM parsing."""

from pathlib import Path
import tomllib
from types import SimpleNamespace
import unittest

from frametrace.triage import classify


def platform(
    name, *, lof=(0, 0), rescue=(0, 0), rescue_allele="A", other=(0, 0), noisy=(0, 0),
    raw=None, low_mapq=0, competing=0, depth_ratio=None, n_gap=False, no_anchor=0,
):
    counts = {"lof": lof, "rescue": rescue, "other": other, "noisy": noisy}
    effective = sum(sum(value) for value in counts.values())
    return SimpleNamespace(
        platform=name,
        counts=counts,
        rescue_allele=rescue_allele if sum(rescue) else None,
        raw_molecules=effective + no_anchor if raw is None else raw,
        low_mapq=low_mapq,
        competing=competing,
        depth_ratio=depth_ratio,
        n_gap=n_gap,
        qualified_non_competing=effective + no_anchor,
        no_anchor=no_anchor,
    )


class TriageThresholdTests(unittest.TestCase):
    def setUp(self):
        with (Path(__file__).resolve().parents[1] / "config" / "defaults.toml").open("rb") as stream:
            self.config = tomllib.load(stream)

    def decision(self, *platforms, hp=False, event_is_indel=True):
        return classify(list(platforms), hp, self.config, event_is_indel=event_is_indel)

    def test_true_and_heterozygote(self):
        cases = [
            ({"lof": (9, 9), "other": (1, 1)}, "CONFIRMED_TRUE_LOF"),
            ({"lof": (5, 5), "rescue": (5, 5)}, "HETEROZYGOUS_LOF"),
        ]
        for counts, expected in cases:
            with self.subTest(expected=expected):
                result = self.decision(platform("hifi", **counts), platform("ont", **counts))
                self.assertEqual(result.label, expected)

    def test_dual_homopolymer_tolerates_ont_noise_at_threshold(self):
        result = self.decision(
            platform("HiFi", rescue=(15, 14)),
            platform("ONT", rescue=(8, 7), other=(2, 3)),
            hp=True,
        )
        self.assertEqual(result.label, "ASSEMBLY_POLISHING_ERROR")
        self.assertEqual(result.subtype, "homopolymer_indel_error")
        snv = self.decision(
            platform("hifi", rescue=(15, 14)), platform("ont", rescue=(8, 7), other=(2, 3)),
            hp=True, event_is_indel=False,
        )
        self.assertEqual(snv.subtype, "non_homopolymer_base_error")

    def test_hifi_exact_bound_requires_more_than_twenty_perfect_votes(self):
        for n in (20, 28, 29):
            with self.subTest(n=n):
                result = self.decision(
                    platform("hifi", rescue=(n // 2, n - n // 2)),
                    platform("ont", rescue=(10, 10)),
                )
                exact = result.details["platforms"]["hifi"]["non_restoration_upper"]
                self.assertAlmostEqual(exact, 1 - 0.05 ** (1 / n))
                if n < 29:
                    self.assertEqual(result.reason_code, "LOW_EFFECTIVE_DEPTH")
                    self.assertEqual(result.details["policy_block"], "HIFI_EXACT_BOUND_REQUIRES_MORE_DEPTH")
                else:
                    self.assertEqual(result.label, "ASSEMBLY_POLISHING_ERROR")
                    self.assertEqual(result.subtype, "non_homopolymer_base_error")

    def test_single_platform_error_policy(self):
        low = self.decision(platform("hifi", rescue=(17, 17)))
        self.assertEqual(low.reason_code, "LOW_EFFECTIVE_DEPTH")
        hifi = platform("hifi", rescue=(17, 18))
        self.assertEqual(self.decision(hifi).label, "ASSEMBLY_POLISHING_ERROR")
        self.assertEqual(self.decision(hifi, hp=True).reason_code, "SINGLE_PLATFORM_HOMOPOLYMER_NEEDS_ORTHOGONAL")
        self.assertEqual(self.decision(platform("ont", rescue=(100, 100))).details["policy_block"],
                         "SINGLE_PLATFORM_ONT_REQUIRES_HIFI")
        self.config["thresholds"]["single_platform_hifi_allow_homopolymer"] = True
        self.assertEqual(self.decision(hifi, hp=True).label, "ASSEMBLY_POLISHING_ERROR")

    def test_exact_bound_counts_other_alleles_as_non_restoration(self):
        hifi = platform("hifi", rescue=(24, 25), other=(1, 0))
        result = self.decision(hifi, platform("ont", rescue=(10, 10)))
        upper = result.details["platforms"]["hifi"]["non_restoration_upper"]
        probability_0_or_1 = (1 - upper) ** 50 + 50 * upper * (1 - upper) ** 49
        self.assertAlmostEqual(probability_0_or_1, 0.05, 10)
        self.assertEqual(result.label, "ASSEMBLY_POLISHING_ERROR")

    def test_exact_bounds_are_reported_for_lof_opinion(self):
        hifi = platform("hifi", lof=(10, 9), other=(0, 1))
        result = self.decision(hifi)
        self.assertEqual(result.label, "CONFIRMED_TRUE_LOF")
        diagnostics = result.details["platforms"]["hifi"]
        self.assertAlmostEqual(diagnostics["lof_upper"], 0.95 ** (1 / 20), 10)
        self.assertEqual(diagnostics["non_restoration_upper"], 1.0)

    def test_homopolymer_uses_distinct_lof_and_non_restoration_bounds(self):
        ont = platform("ont", rescue=(10, 10))
        hifi = platform("hifi", rescue=(14, 15), other=(1, 0))
        homopolymer = self.decision(hifi, ont, hp=True)
        evidence = homopolymer.details["platforms"]["hifi"]
        self.assertLessEqual(evidence["lof_upper"], 0.10)
        self.assertGreater(evidence["non_restoration_upper"], 0.10)
        self.assertLessEqual(evidence["non_restoration_upper"], 0.15)
        self.assertEqual(homopolymer.label, "ASSEMBLY_POLISHING_ERROR")
        self.assertEqual(self.decision(hifi, ont).label, "ASSEMBLY_POLISHING_ERROR")
        # A single other vote among 29 has upper bound 0.1534, between
        # the new non-HP limit of 0.15 and HP limit of 0.20.
        one_other = platform("hifi", rescue=(14, 14), other=(1, 0))
        self.assertEqual(self.decision(one_other, ont).details["policy_block"], "HIFI_NON_RESTORATION_BOUND")
        self.assertEqual(self.decision(one_other, ont, hp=True).label, "ASSEMBLY_POLISHING_ERROR")

        lof = self.decision(platform("hifi", rescue=(14, 15), lof=(1, 0)), ont, hp=True)
        self.assertEqual(lof.label, "INSUFFICIENT_EVIDENCE_UNRESOLVED")
        self.assertEqual(lof.details["policy_block"], "HIFI_LOF_BOUND")
        self.assertAlmostEqual(lof.details["platforms"]["hifi"]["lof_upper"], evidence["non_restoration_upper"])

        high_non_restoration = self.decision(platform("hifi", rescue=(14, 13), other=(1, 1)), ont, hp=True)
        self.assertEqual(high_non_restoration.details["policy_block"], "HIFI_NON_RESTORATION_BOUND")
        perfect_but_shallow = self.decision(platform("hifi", rescue=(14, 14)), ont, hp=True)
        self.assertEqual(perfect_but_shallow.reason_code, "LOW_EFFECTIVE_DEPTH")
        self.assertEqual(perfect_but_shallow.details["platforms"]["hifi"]["minimum_exact_depth"], 29)

    def test_anchor_guard_blocks_only_polishing_above_one_quarter(self):
        hifi = platform("hifi", rescue=(15, 15), no_anchor=10)
        ont = platform("ont", rescue=(12, 12), no_anchor=8)
        boundary = self.decision(hifi, ont)
        self.assertEqual(boundary.details["platforms"]["hifi"]["anchor_failure_fraction"], 0.25)
        self.assertEqual(boundary.details["platforms"]["ont"]["anchor_failure_fraction"], 0.25)
        self.assertEqual(boundary.label, "ASSEMBLY_POLISHING_ERROR")

        poor_anchors = self.decision(hifi, platform("ont", rescue=(12, 12), no_anchor=9))
        self.assertEqual(poor_anchors.label, "INSUFFICIENT_EVIDENCE_UNRESOLVED")
        self.assertEqual(poor_anchors.reason_code, "STRAND_BIAS_OR_NOISY_ALLELES")
        self.assertEqual(poor_anchors.details["policy_block"], "EXCESSIVE_ANCHOR_FAILURE")
        self.assertEqual(poor_anchors.details["anchor_blocking_platforms"], ["ont"])

        true_lof = self.decision(platform("hifi", lof=(15, 15), no_anchor=11),
                                 platform("ont", lof=(12, 12), no_anchor=9))
        self.assertEqual(true_lof.label, "CONFIRMED_TRUE_LOF")
        het = self.decision(platform("hifi", lof=(8, 8), rescue=(7, 7), no_anchor=11),
                            platform("ont", lof=(6, 6), rescue=(6, 6), no_anchor=9))
        self.assertEqual(het.label, "HETEROZYGOUS_LOF")

    def test_repeated_lof_reads_veto_rescue(self):
        cases = [
            (platform("hifi", rescue=(57, 57), lof=(3, 3)), platform("ont", rescue=(10, 10))),
            (platform("hifi", rescue=(25, 25)), platform("ont", rescue=(18, 18), lof=(2, 2))),
        ]
        for hifi, ont in cases:
            with self.subTest(hifi=hifi.counts, ont=ont.counts):
                result = self.decision(hifi, ont)
                self.assertEqual(result.label, "INSUFFICIENT_EVIDENCE_UNRESOLVED")
                self.assertEqual(result.details["policy_block"], "BOTH_STRANDS_LOF_VETO")

    def test_platform_disagreements_include_rescue_identity(self):
        hifi = platform("hifi", rescue=(20, 20))
        for ont in [platform("ont", lof=(10, 10)), platform("ont", rescue=(10, 10), rescue_allele="T")]:
            with self.subTest(ont=ont):
                self.assertEqual(self.decision(hifi, ont).label, "PLATFORM_DISCORDANT_UNRESOLVED")

    def test_mapping_thresholds_and_gap_precedence(self):
        for signals in ({"low_mapq": 3, "raw": 10}, {"competing": 2, "raw": 10}, {"depth_ratio": 1.8}):
            with self.subTest(signals=signals):
                self.assertEqual(self.decision(platform("hifi", **signals)).label, "AMBIGUOUS_PARALOG_OR_MAPPING")
        result = self.decision(platform("hifi", raw=10, low_mapq=9, n_gap=True))
        self.assertEqual(result.reason_code, "N_GAP_IN_WINDOW")
        self.assertEqual(result.details["platforms"]["hifi"]["mapping_flags"], ["LOW_OR_UNKNOWN_MAPQ"])

    def test_remaining_insufficient_reasons_are_distinct(self):
        strand_bias = platform("hifi", lof=(10, 1), rescue=(0, 9))
        self.assertEqual(self.decision(strand_bias).reason_code, "STRAND_BIAS_OR_NOISY_ALLELES")
        multi = platform("hifi", lof=(6, 6), rescue=(2, 2), other=(2, 2))
        self.assertEqual(self.decision(multi).reason_code, "MULTI_ALLELIC_OR_BORDERLINE_AF")
        self.assertEqual(self.decision(platform("hifi")).reason_code, "LOW_EFFECTIVE_DEPTH")


if __name__ == "__main__":
    unittest.main()
