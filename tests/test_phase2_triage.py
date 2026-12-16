"""Synthetic, per-molecule acceptance tests for the v2 decision layer."""

from dataclasses import replace
from pathlib import Path
import tomllib
import unittest

from frametrace.evidence import PlatformEvidence, evidence_dict
from frametrace.triage import (
    AMBIGUOUS_PARALOG_OR_MAPPING as MAPPING,
    ASSEMBLY_POLISHING_ERROR as ERROR,
    CONFIRMED_TRUE_LOF as LOF,
    HETEROZYGOUS_LOF as HET,
    INSUFFICIENT_EVIDENCE_UNRESOLVED as UNRESOLVED,
    PLATFORM_DISCORDANT_UNRESOLVED as CONFLICT,
    classify,
)


WGS = "illumina_wgs"
RNA = "illumina_rnaseq"
NO_VOTES = (0, 0)


def sample(name="hifi", rescue=NO_VOTES, *, lof=NO_VOTES, other=NO_VOTES, noisy=NO_VOTES,
           allele="T", no_anchor=0, hp=0, low_mapq=0, competing=0, **extra):
    counts = dict(lof=lof, rescue=rescue, other=other, noisy=noisy)
    qualified = sum(map(sum, counts.values())) + no_anchor
    return PlatformEvidence(
        platform=name, counts=counts, rescue_allele=allele if sum(rescue) else None,
        raw_molecules=qualified + low_mapq + competing,
        low_mapq=low_mapq, competing=competing, no_anchor=no_anchor,
        qualified_non_competing=qualified, homopolymer_length=hp, homopolymer=hp >= 5, **extra,
    )


class V2Decisions(unittest.TestCase):
    def setUp(self):
        with (Path(__file__).resolve().parents[1] / "config/defaults.toml").open("rb") as fh:
            self.config = tomllib.load(fh)
        self.rules = self.config["thresholds"]
        self.clean = sample(rescue=(20, 20))

    def call(self, *inputs):
        return classify(list(inputs), any(e.homopolymer for e in inputs), self.config)

    def test_called_depth_is_strand_specific_and_excludes_noise(self):
        for name in ("hifi", "ont", WGS, RNA):
            with self.subTest(platform=name):
                for rescue, noisy in [((9, 10), (1, 0)), ((4, 16), (1, 0))]:
                    obs = sample(name, rescue, noisy=noisy)
                    partner = sample("ont", (10, 10)) if name == "hifi" else self.clean
                    result = self.call(partner, obs)
                    self.assertEqual(result.reason_code, "LOW_EFFECTIVE_DEPTH")
                    stats = result.details["platforms"][name]
                    self.assertEqual(stats["raw_anchored_depth"], sum(rescue) + 1)
                    self.assertEqual(stats["called_depth_by_strand"], rescue)
                    self.assertEqual(stats["effective_depth"], sum(rescue))
                    for field in ("called_depth", "called_depth_by_strand", "raw_anchored_depth", "noisy_fraction"):
                        self.assertEqual(stats[field], evidence_dict(obs)[field])

    def test_called_denominators_and_peak(self):
        ont = sample("ont", (16, 18), lof=(1, 1), other=(3, 1), noisy=(6, 5),
                     allele_counts={"assembly": (1, 1), "T": (16, 18), "G": (1, 1), "C": (2, 0)})
        result = self.call(self.clean, ont)
        self.assertEqual(result.label, ERROR)
        stats = result.details["platforms"]["ont"]
        self.assertEqual(stats["called_depth"], 40)
        self.assertEqual(stats["raw_anchored_depth"], 51)
        self.assertAlmostEqual(stats["noisy_fraction"], 11 / 51)
        self.assertEqual(stats["lof_fraction"], .05)
        self.assertEqual(stats["rescue_fraction"], .85)
        self.assertEqual(stats["other_peak_fraction"], .05)
        self.assertEqual(stats["rescue_fraction_by_strand"], (.80, .90))
        self.assertEqual(stats["lof_fraction_by_strand"], (.05, .05))

    def test_noise_boundary_for_each_platform(self):
        for name in ("hifi", "ont", WGS, RNA):
            with self.subTest(platform=name):
                # Sufficient depth to clear the broader HiFi non-restoration
                # bound even when exactly 10% of observations are noisy.
                n, k = (105, 45) if name == "ont" else (135, 15)
                self.assertEqual(self.rules[name]["max_noisy_fraction"], k / 150)
                accepted = sample(name, (n, n), noisy=(k, k))
                rejected = sample(name, (n, n), noisy=(k + 1, k))
                for value, expected in [(accepted, "rescue"), (rejected, None)]:
                    q = self.call(self.clean, value) if name != "hifi" else self.call(value)
                    self.assertEqual(q.details["platforms"][name]["opinion"], expected)
                    if expected is None:
                        self.assertEqual(q.reason_code, "STRAND_BIAS_OR_NOISY_ALLELES")
                    else:
                        self.assertEqual(q.label, ERROR)

    def test_hifi_single_floor_counts_only_called_and_reports_upper_bounds(self):
        self.assertEqual(self.rules["single_platform_hifi_min_effective_depth"], 35)
        low = self.call(sample(rescue=(17, 17), noisy=(0, 1)))
        self.assertEqual(low.details["policy_block"], "SINGLE_PLATFORM_HIFI_MIN_DEPTH")
        for hifi in [sample(rescue=(20, 20), other=(0, 1)), sample(rescue=(20, 20), noisy=(0, 1))]:
            result = self.call(hifi)
            self.assertEqual(result.label, ERROR)
            stats = result.details["platforms"]["hifi"]
            self.assertAlmostEqual(stats["lof_upper"], 1 - .05 ** (1 / hifi.called_depth))
            self.assertAlmostEqual(stats["non_restoration_upper"], .11055, delta=.0001)
        # A true LOF molecule at exactly the same depth has its own stricter limit.
        self.assertEqual(self.call(sample(rescue=(20, 20), lof=(1, 0))).details["policy_block"],
                         "HIFI_LOF_BOUND")
        all_noisy = self.call(sample(noisy=(20, 20))).details["platforms"]["hifi"]
        self.assertIsNone(all_noisy["lof_upper"])
        self.assertEqual(all_noisy["non_restoration_upper"], 1.0)

    def test_hifi_single_hp_rates_are_separate(self):
        # 91% overall with one strand exactly at 85% clears the HP-specific floor.
        hp = sample(rescue=(85, 97), other=(15, 3), hp=6)
        self.assertEqual(self.call(hp).reason_code, "SINGLE_PLATFORM_HOMOPOLYMER_NEEDS_ORTHOGONAL")
        self.rules["single_platform_hifi_allow_homopolymer"] = True
        self.assertEqual(self.call(hp).label, ERROR)
        self.assertEqual(self.call(replace(hp, homopolymer=False, homopolymer_length=2)).label, UNRESOLVED)
        self.assertEqual(self.call(sample(rescue=(84, 100), other=(16, 0), hp=6)).label, UNRESOLVED)
        self.assertEqual(self.call(sample(rescue=(90, 100), other=(10, 0))).label, ERROR)
        self.assertEqual(self.call(sample(rescue=(89, 100), other=(11, 0))).label, UNRESOLVED)

    def test_ont_policy_is_explicit_and_length_bounded(self):
        weak = sample("ont", (5, 7), other=(5, 3), hp=5)
        self.assertEqual(self.rules["ont_long_hp_policy"], "require_agreement")
        self.assertEqual(self.call(self.clean, weak).label, UNRESOLVED)
        self.rules["ont_long_hp_policy"] = "conflict_veto_only"
        result = self.call(self.clean, weak)
        self.assertTrue(result.details["ont_conflict_veto_only_active"])
        self.assertEqual(result.label, ERROR)
        self.rules["ont_long_hp_min_length"] = 6
        self.assertEqual(self.call(self.clean, weak).label, UNRESOLVED)
        self.assertEqual(self.call(self.clean, replace(weak, homopolymer_length=6)).label, ERROR)
        self.rules["ont_long_hp_policy"] = "typo"
        with self.assertRaises(ValueError):
            self.call(self.clean, weak)

    def test_veto_only_does_not_waive_any_guard(self):
        self.rules["ont_long_hp_policy"] = "conflict_veto_only"
        for evidence, expected in [
            (dict(rescue=(5, 5), other=(5, 4)), UNRESOLVED),
            (dict(rescue=(3, 10), other=(1, 6)), UNRESOLVED),
            (dict(rescue=(5, 5), other=(5, 5), noisy=(5, 4)), UNRESOLVED),
            (dict(rescue=(5, 5), other=(5, 5), no_anchor=7), UNRESOLVED),
            (dict(rescue=(5, 5), other=(5, 5), competing=5), MAPPING),
            (dict(rescue=(5, 5), other=(5, 5), low_mapq=10), MAPPING),
            (dict(rescue=(5, 5), other=(5, 5), depth_ratio=1.8), MAPPING),
            (dict(rescue=(5, 5), other=(5, 5), local_ambiguous=4,
                  local_ambiguous_by_strand=(2, 2)), UNRESOLVED),
            (dict(rescue=(5, 5), other=(5, 5), allele="G"), CONFLICT),
            (dict(lof=(10, 10)), CONFLICT),
            (dict(lof=(5, 5), rescue=(5, 5)), CONFLICT),
        ]:
            with self.subTest(evidence=evidence):
                self.assertEqual(self.call(self.clean, sample("ont", hp=8, **evidence)).label, expected)
        # Four LOF votes among 40 callable molecules satisfy the veto, even
        # when 10 noisy molecules would otherwise dilute the fraction to 8%.
        ont = sample("ont", (10, 10), lof=(2, 2), other=(8, 8), noisy=(5, 5), hp=7)
        self.assertEqual(self.call(self.clean, ont).details["policy_block"], "BOTH_STRANDS_LOF_VETO")

    def test_original_and_minimal_window_vetoes_are_unioned(self):
        for extra, label in [
            (dict(lof=(2, 2)), UNRESOLVED),
            (dict(no_anchor=14), UNRESOLVED),
            (dict(local_ambiguous=3, local_ambiguous_by_strand=(2, 1)), UNRESOLVED),
            (dict(local_ambiguous=1, local_ambiguous_by_strand=(1, 0)), ERROR),
            (dict(n_gap=True), UNRESOLVED),
            (dict(competing=10), MAPPING),
        ]:
            with self.subTest(extra=extra):
                original = sample(rescue=(18, 18), **extra)
                evidence = replace(self.clean, original_window=original)
                result = self.call(evidence)
                self.assertEqual(result.label, label)
                self.assertIn("hifi", result.details["original_windows"])

    def test_wgs_and_rna_are_distinct_roles(self):
        hifi = sample(rescue=(15, 14), hp=8)
        for p in (WGS, RNA):
            with self.subTest(platform=p):
                partner = sample(p, (10, 10))
                self.assertEqual(self.call(hifi, partner).label, ERROR)
                self.assertNotEqual(self.call(partner).label, ERROR)
                self.assertEqual(self.call(hifi, replace(partner, rescue_allele="G")).label, CONFLICT)
                self.assertEqual(self.call(hifi, sample(p, (9, 10))).label, UNRESOLVED)
                self.assertEqual(self.call(hifi, sample(p, (10, 10), competing=5)).label, MAPPING)
                self.assertEqual(self.call(hifi, sample(p, (28, 29), lof=(2, 1))).label, UNRESOLVED)
        self.assertEqual(self.call(sample(WGS, lof=(10, 10))).label, LOF)
        self.assertEqual(self.call(sample(RNA, lof=(10, 10))).label, UNRESOLVED)
        hifi_lof = sample(lof=(12, 12))
        self.assertEqual(self.call(hifi_lof, sample(WGS, (10, 10))).label, CONFLICT)

    def test_rna_cannot_reverse_dna_genotypes(self):
        for dna, label in [(sample(lof=(10, 10)), LOF), (sample(rescue=(5, 5), lof=(5, 5)), HET)]:
            for rna in [sample(RNA), sample(RNA, (2, 3)), sample(RNA, (15, 15)),
                        sample(RNA, (10, 10), low_mapq=12, local_ambiguous=3,
                               local_ambiguous_by_strand=(2, 1), n_gap=True),
                        sample(RNA, (9, 9), noisy=(5, 5)), sample(RNA, lof=(12, 12))]:
                with self.subTest(label=label, rna=rna):
                    result = self.call(rna, dna)
                    self.assertEqual(result.label, label)
                    context = result.details["rna"]
                    self.assertEqual(context["called_depth"], rna.called_depth)
                    if not rna.raw_molecules:
                        self.assertEqual(context["expression_status"], "NO_COVERAGE")
                        self.assertTrue(context["nmd_or_allele_specific_expression_compatible"])
        self.assertEqual(self.call(sample(rescue=(15, 15), hp=5), sample(RNA)).label, UNRESOLVED)
        self.assertEqual(self.call(self.clean, sample("ont", lof=(10, 10)), sample(RNA)).label, CONFLICT)

    def test_local_projection_ambiguity_and_discordance(self):
        amb = sample("ont", (7, 8), lof=(3, 3), local_ambiguous=4, local_ambiguous_by_strand=(2, 2))
        self.assertEqual(self.call(amb).details["policy_block"], "AMBIGUOUS_LOCAL_HAPLOTYPE")
        self.assertEqual(self.call(self.clean, amb).label, CONFLICT)
        self.assertEqual(self.call(sample(rescue=(17, 18), local_ambiguous=1,
                                          local_ambiguous_by_strand=(1, 0))).label, ERROR)
        self.assertEqual(self.call(sample("ont", (15, 15))).label, UNRESOLVED)

    def test_local_ambiguity_recurrence_boundaries(self):
        # Ambiguous counts are overlapping annotations on called evidence.
        for name in ("hifi", WGS, RNA, "ont"):
            if name == "ont":
                cases = [(40, (2, 2), False), (40, (3, 3), True), (40, (5, 1), False),
                         (40, (9, 0), False), (40, (0, 10), True), (20, (2, 2), True),
                         (20, (2, 1), False), (41, (3, 3), False)]
            else:
                cases = [(40, (1, 1), False), (60, (2, 1), True), (61, (1, 2), False),
                         (40, (0, 5), False), (40, (6, 0), True), (40, (0, 6), True)]
            for n, counts, blocked in cases:
                with self.subTest(platform=name, depth=n, counts=counts):
                    partner = sample(name, (n // 2, n - n // 2), local_ambiguous=sum(counts),
                                     local_ambiguous_by_strand=counts)
                    decision = self.call(partner) if name == "hifi" else self.call(self.clean, partner)
                    info = decision.details["platforms"][name]
                    self.assertEqual(info["local_ambiguous_by_strand"], counts)
                    self.assertEqual(info["local_ambiguous_fraction"], sum(counts) / n)
                    self.assertEqual(info["local_ambiguous_single_strand_fraction"], max(counts) / n)
                    self.assertEqual(info["local_ambiguous_veto"], blocked)
                    self.assertEqual(decision.label, UNRESOLVED if blocked else ERROR)
                    if blocked:
                        self.assertEqual(decision.details["policy_block"], "AMBIGUOUS_LOCAL_HAPLOTYPE")

    def test_local_ambiguity_uses_called_and_keeps_strand_counts_consistent(self):
        # 6/40 = 15% ONT even with 10 additional noisy molecules.
        ont = sample("ont", (20, 20), noisy=(5, 5), local_ambiguous=6, local_ambiguous_by_strand=(3, 3))
        self.assertEqual(self.call(self.clean, ont).details["policy_block"], "AMBIGUOUS_LOCAL_HAPLOTYPE")
        self.rules["ont"]["local_ambiguous_min_fraction"] = 0.151
        self.assertEqual(self.call(self.clean, ont).label, ERROR)
        for counts in ((0, 0), (-1, 7), (6,), (21, 0)):
            with self.assertRaisesRegex(ValueError, "local ambiguity"):
                self.call(self.clean, replace(ont, local_ambiguous_by_strand=counts))


if __name__ == "__main__":
    unittest.main()
