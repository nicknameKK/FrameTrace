"""Synthetic v2.1 regression cases for recurrence and anchor accounting."""
import unittest

from frametrace import triage as t
from frametrace.evidence import evidence_dict

if __package__:
    from . import test_phase2_evidence as fx
    from .test_phase2_triage import sample
else:
    import test_phase2_evidence as fx
    from test_phase2_triage import sample


LEFT, RIGHT, SITE = fx.LEFT, fx.RIGHT, fx.SITE
WGS = fx.WGS
ERROR = t.ASSEMBLY_POLISHING_ERROR
ABSTAIN = t.INSUFFICIENT_EVIDENCE_UNRESOLVED


def slipped(name, base, reverse=False, mate=0):
    """One left-flank insertion and an independent, exact core repair."""
    seq = LEFT[:-5] + base + LEFT[-5:] + RIGHT
    ops = [(7, SITE - 5), (1, 1), (7, 5), (2, 1), (7, len(RIGHT))]
    return fx.record(name, seq, ops, reverse, mate=mate)


def fragment(name, kind, mate=0, reverse=False):
    """All fragments overlap the candidate. Only some span both anchors."""
    left, right = LEFT, RIGHT
    if kind in ("edits", "skip_after_edits"):
        left = LEFT[:-7] + LEFT[-7:-5].translate(str.maketrans("ACGT", "TGCA")) + LEFT[-5:]
    ops = [(0, SITE), (2, 1)]
    if kind in ("short", "clip", "partial_lof"):
        right = RIGHT[:5]
        if kind == "partial_lof":
            return fx.record(name, LEFT + "C" + right, reverse=reverse, mate=mate)
        ops.append((7, len(right)))
        if kind == "clip":
            right += "ACGT"
            ops.append((4, 4))
    elif kind == "skip_after_edits":
        # Invalid anchor takes precedence over edits observed earlier.
        ops += [(7, 5), (3, 1), (7, len(RIGHT) - 6)]
        right = RIGHT[:5] + RIGHT[6:]
    else:
        if kind not in ("edits", "good"):
            raise ValueError(kind)
        ops.append((7, len(right)))
    return fx.record(name, left + right, ops, reverse, mate=mate)


def fragments(kind, count):
    return [fragment(f"{kind}_{i}", kind, reverse=bool(i % 2)) for i in range(count)]


class GuardTests(unittest.TestCase):
    # Use actual BAM/BAI and the serialized evidence on hosts with pysam.
    setUp = fx.Phase2Projection.setUp
    observe = fx.Phase2Projection.observe

    def call(self, *ev):
        return t.classify(list(ev), any(e.homopolymer for e in ev), self.cfg)

    def test_v21_ont_recurrence_in_any_cluster(self):
        c = fx.candidate()
        hifi = self.observe(c, fx.votes(c, 40, True))
        for name, pattern, veto in (
            ("scattered", [(1, 1)] * 4, False),
            ("bilateral_exact_boundary", [(3, 3)], True),
            ("smaller_recurrent", [(7, 0), (3, 3)], True),
            ("single_strand_exact_boundary", [(10, 0)], True),
        ):
            with self.subTest(name=name):
                rr = []
                for base, counts in zip("ACGT", pattern):
                    for strand, n in enumerate(counts):
                        for _ in range(n):
                            rr.append(slipped(f"s{len(rr)}", base, bool(strand)))
                rr += fx.votes(c, 40 - len(rr), True)
                ont = self.observe(c, rr, "ont")
                self.assertEqual(ont.called_depth, 40)
                self.assertEqual(ont.local_ambiguous, sum(map(sum, pattern)))
                self.assertCountEqual(ont.local_ambiguous_clusters.values(), pattern)
                self.assertCountEqual(ont.local_event_clusters.values(), pattern)
                result = self.call(hifi, ont)
                stats = result.details["platforms"]["ont"]
                self.assertEqual(stats["local_ambiguous_fraction"], ont.local_ambiguous / 40)
                for field in ("local_exact_veto", "local_event_veto", "local_ambiguous_veto"):
                    self.assertEqual(stats[field], veto)
                self.assertEqual(result.label, ABSTAIN if veto else ERROR)
                self.assertEqual(result.details.get("policy_block"), "AMBIGUOUS_LOCAL_HAPLOTYPE" if veto else None)

    def test_v21_wgs_short_vs_bad_anchor(self):
        c = fx.candidate()
        hifi = self.observe(c, fx.votes(c, 40, True))
        for kind in ("short", "edits", "clip", "skip_after_edits"):
            with self.subTest(kind=kind):
                wgs = self.observe(c, fx.votes(c, 40, True) + fragments(kind, 20), WGS)
                self.assertEqual((wgs.called_depth, wgs.qualified_non_competing, wgs.no_anchor), (40, 60, 20))
                self.assertEqual(wgs.non_spanning, 20 if kind in ("short", "clip") else 0)
                self.assertEqual(wgs.spanning, 60 - wgs.non_spanning)
                self.assertEqual(wgs.non_spanning_clipped, 20 if kind == "clip" else 0)
                self.assertEqual(wgs.anchor_edit_failed, 20 if kind == "edits" else 0)
                self.assertEqual(wgs.anchor_residual, 20 if kind == "skip_after_edits" else 0)
                result = self.call(hifi, wgs)
                stats = result.details["platforms"][WGS]
                self.assertEqual(stats["raw_anchor_failure_fraction"], 20 / 60)
                self.assertEqual(stats["anchor_failure_fraction"], wgs.anchor_edit_failed / wgs.spanning)
                self.assertEqual(result.label, ERROR if kind == "short" else ABSTAIN)
                if kind == "edits":
                    self.assertEqual(result.details["policy_block"], "EXCESSIVE_ANCHOR_FAILURE")

    def test_v21_wgs_ordinary_ends_cannot_dilute_structural_failures(self):
        c = fx.candidate()
        hifi = self.observe(c, fx.votes(c, 40, True))
        for bad in (5, 6):
            # Ten short, ordinary ends do not affect either denominator.
            # 5 bad + 5 clipped among 40 is exactly allowed. One more
            # failure must block even though neither class alone exceeds 25%.
            rr = fx.votes(c, 30, True) + fragments("short", 10) + fragments("clip", 5)
            wgs = self.observe(c, rr + fragments("edits", bad), WGS)
            result = self.call(hifi, wgs)
            with self.subTest(bad=bad):
                self.assertEqual(wgs.spanning, 30 + bad)
                self.assertEqual(wgs.non_spanning_clipped, 5)
                self.assertEqual(result.details["platforms"][WGS]["anchor_failure_fraction"], bad / (30 + bad))
                self.assertEqual(result.label, ERROR if bad == 5 else ABSTAIN)

    def test_v21_wgs_pairs_count_once_and_partial_mates_never_rescue(self):
        # A full mate can rescue a fragment. A contradictory partial mate
        # still contributes a noisy fragment. Two short mates add no votes.
        rr = []
        for i, kinds in enumerate((("short", "good"), ("partial_lof", "good"), ("clip", "short"),
                                   ("edits", "short"), ("edits", "good"), ("short", "short"))):
            rr.extend(fragment(f"pair{i}", kind, j, j == 2) for j, kind in enumerate(kinds, 1))
        rr += [slipped("both", "G", False, 1), slipped("both", "G", True, 2)]
        e = self.observe(fx.candidate(), rr, WGS)
        self.assertEqual((e.raw_molecules, e.qualified_non_competing, e.spanning), (7, 7, 5))
        self.assertEqual((e.no_anchor, e.non_spanning, e.non_spanning_clipped, e.anchor_edit_failed), (3, 2, 1, 1))
        self.assertEqual((e.raw_anchored_depth, e.mate_conflict, e.called_depth), (4, 1, 3))
        self.assertEqual(e.local_ambiguous_by_strand, (1, 0))
        self.assertEqual(list(e.local_ambiguous_clusters.values()), [(1, 0)])
        self.assertEqual(list(e.local_event_clusters.values()), [(1, 0)])

    def test_v21_zero_spanning_is_not_a_zero_failure_rate(self):
        c = fx.candidate()
        hifi = self.observe(c, fx.votes(c, 40, True))
        wgs = self.observe(c, fragments("short", 50), WGS)
        self.assertEqual((wgs.spanning, wgs.called_depth, wgs.no_anchor), (0, 0, 50))
        result = self.call(hifi, wgs)
        self.assertEqual(result.label, ABSTAIN)
        self.assertEqual(result.reason_code, "LOW_EFFECTIVE_DEPTH")
        self.assertIsNone(result.details["platforms"][WGS]["anchor_failure_fraction"])

    def test_v21_reduced_G_must_honor_original_window_recurrence(self):
        left, right = LEFT[:-1] + "A", "C" + RIGHT[1:]
        c = fx.Candidate("twoG", "chr", SITE, "GT", None, "frameshift", "tx", "+",
                         dict(protein_cigar_op="G", missing_base_count=1, coding_fragment="GT",
                              insertion_breakpoints=[SITE, SITE + 1, SITE + 2], expected_amino_acid="R"))
        # The recurrent deletion is inside only the original right anchor.
        suffix = c.ref + right
        rr = []
        for i in range(40):
            ops = [(7, SITE), (1, 1)]
            tail = suffix
            if i < 4:
                ops += [(7, 11), (2, 1), (7, len(suffix) - 12)]
                tail = suffix[:11] + suffix[12:]
            else:
                ops += [(7, len(suffix))]
            rr.append(fx.record(str(i), left + "C" + tail, ops, bool(i % 2)))
        e = self.observe(c, rr, "hifi", left + suffix)
        self.assertEqual(e.window_status, "MINIMAL_G")
        self.assertEqual(e.local_ambiguous_clusters, {})
        self.assertEqual(evidence_dict(e)["original_window"]["spanning"], 40)
        self.assertEqual(list(e.original_window.local_ambiguous_clusters.values()), [(2, 2)])
        decision = self.call(e)
        self.assertFalse(decision.details["platforms"]["hifi"]["local_ambiguous_veto"])
        self.assertTrue(decision.details["original_windows"]["hifi"]["local_ambiguous_veto"])
        self.assertEqual(decision.details["policy_block"], "AMBIGUOUS_LOCAL_HAPLOTYPE")
        self.assertEqual(decision.label, ABSTAIN)

    def test_v21_counts_only_retain_original_vetoes(self):
        for kwargs, block in (
            (dict(local_ambiguous=3, local_ambiguous_by_strand=(1, 2)), "AMBIGUOUS_LOCAL_HAPLOTYPE"),
            (dict(no_anchor=20), "EXCESSIVE_ANCHOR_FAILURE"),
        ):
            with self.subTest(block=block):
                e = sample(rescue=(20, 20), **kwargs)
                self.assertIsNone(e.local_ambiguous_clusters)
                self.assertIsNone(e.spanning)
                decision = self.call(e)
                self.assertEqual(decision.label, ABSTAIN)
                self.assertEqual(decision.details["policy_block"], block)
