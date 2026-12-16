"""Synthetic fragmentation and false-veto controls for v2.1 local haplotypes.

Set PHASE21_STRESS to a fresh TSV path to retain the real FASTA/BAM/BAI
fixtures and per-window evidence beside the report.
"""
import csv
import os
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
import tomllib
import unittest

from frametrace import triage as t
if __package__:
    from . import test_phase2_evidence as fx
else:
    import test_phase2_evidence as fx


# The core is an isolated C deleted on every repaired read. A separate A4
# at [-7,-3) can absorb alternative CIGAR placements of a flank insertion
# or deletion. Neither A4 nor the simulated errors intersect the core.
LEFT = fx.LEFT[:-8] + "GAAAATAG"
RIGHT = fx.RIGHT
DEPTH = 40
LOCAL = "AMBIGUOUS_LOCAL_HAPLOTYPE"
ABSTAIN = t.INSUFFICIENT_EVIDENCE_UNRESOLVED
ERROR = t.ASSEMBLY_POLISHING_ERROR


def fragment(i, reverse, cut, inserted, substitution=None, extra=None, left=LEFT):
    """A flank edit, repaired core, and optional unrelated error in the other flank."""
    pos = len(left) + cut
    width = int(not inserted)
    flank = left[:pos] + inserted + left[pos + width:]
    cigar = [(7, pos), (1 if inserted else 2, 1), (7, -cut - width), (2, 1)]
    right = RIGHT
    if substitution:
        k, base = substitution
        right = right[:k] + base + right[k+1:]
    if extra:
        k, base = extra
        cigar.extend([(0, k), (1, 1), (0, len(right) - k)])
        right = right[:k] + base + right[k:]
    else:
        cigar.append((0, len(right)))
    return fx.record(f"variant_{i}", flank + right, cigar, reverse)


def fragmented(support, seed, event, noise):
    """Separate full sequences without changing the common left-hand event."""
    rng = Random(seed)
    n = sum(support)
    reverse = [False] * support[0] + [True] * support[1]
    rng.shuffle(reverse)
    # Exact single-base substitutions are sampled without replacement.
    substitutions = [(k, b) for k in range(2, 10) for b in "ACGT" if b != RIGHT[k]]
    # The extra slip cannot left-shift onto its neighbor or the common event.
    extras = [(k, b) for k in range(3, 10) for b in "ACGT" if b not in RIGHT[k-1:k+1]]
    rng.shuffle(substitutions)
    rng.shuffle(extras)
    offsets = list(range(-7, -2 if event == "I" else -3))
    rng.shuffle(offsets)
    return [fragment(i, reverse[i], offsets[i % len(offsets)], "A" if event == "I" else "",
                     substitutions[i] if noise == "snp" else None,
                     extras[i] if noise == "slip" else None) for i in range(n)]


class HaplotypeStress(unittest.TestCase):
    observe = fx.Phase2Projection.observe

    def setUp(self):
        self.cfg = tomllib.loads(fx.DEFAULTS.read_text(encoding="utf8"))
        self.index, self.inputs = 0, {}
        self.report = os.getenv("PHASE21_STRESS")
        if self.report:
            self.assertIsNotNone(fx.pysam, "Retained stress fixtures require indexed BAMs")
            p = Path(self.report)
            self.root = p.parent / (p.stem + "_bam") / self._testMethodName
            self.root.mkdir(parents=True)
        else:
            tmp = TemporaryDirectory()
            self.addCleanup(tmp.cleanup)
            self.root = Path(tmp.name)

    def evaluate(self, name, platform, variants, *, expected, block="", event_veto=False,
                 exact_veto=False, support=None, seed=None, depth=DEPTH, left=LEFT, lof=0, noisy=0):
        c = fx.candidate()
        background = fx.votes(c, depth - len(variants) - lof, True, start=left)
        for r in background[:noisy]:
            r.query_qualities[fx.SITE - 1] = 1
        reads = variants + background + fx.votes(c, lof, False, "lof", start=left)
        reference = left + c.ref + RIGHT
        e = self.observe(c, reads, platform, reference)
        evidence = [e]
        if platform != "hifi":
            # A true heterozygote shares both peaks with HiFi. The low-frequency
            # veto test instead keeps the secondary peak confined to ONT.
            hi_lof = lof if lof == depth // 2 else 0
            hi = fx.votes(c, depth-hi_lof, True, start=left)
            hi += fx.votes(c, hi_lof, False, "lof", start=left)
            evidence.insert(0, self.observe(c, hi, "hifi", reference))
        decision = t.classify(evidence, False, self.cfg)
        detail = decision.details["platforms"][platform]
        exact = e.local_ambiguous_clusters
        shared = e.local_event_clusters
        peak = max(map(sum, exact.values()), default=0)
        strand = (sum(not r.is_reverse for r in variants), sum(r.is_reverse for r in variants))
        event_peak = max(map(sum, shared.values()), default=0)
        self.assertEqual(e.called_depth, depth-noisy, name)
        self.assertEqual(sum(e.counts["noisy"]), noisy, name)
        self.assertEqual(sum(e.counts["lof"]), lof, name)
        self.assertEqual(sum(e.counts["rescue"]), depth-noisy-lof, name)
        self.assertEqual(e.local_ambiguous, len(variants), name)
        self.assertEqual(tuple(e.local_ambiguous_by_strand), strand, name)
        self.assertEqual(tuple(sum(v[s] for v in exact.values()) for s in (0, 1)), strand, name)
        self.assertEqual(detail["local_ambiguous"], len(variants), name)
        self.assertEqual(detail["local_peak_fraction"], peak / e.called_depth, name)
        if support:
            self.assertEqual(strand, support, name)
            self.assertEqual(peak, len(variants) if exact_veto else 1, name)
            self.assertEqual(sum(tuple(x) == support for x in shared.values()), 1, name)
        else:
            self.assertEqual(event_peak, 2, name)
            self.assertTrue(detail["local_pooled_veto"], name)
        self.assertEqual(detail["local_exact_veto"], exact_veto, name)
        self.assertEqual(detail["local_event_veto"], event_veto, name)
        self.assertEqual(detail["local_ambiguous_veto"], exact_veto or event_veto, name)
        self.assertEqual(decision.label, expected, name)
        self.assertEqual(decision.details.get("policy_block", ""), block, name)
        if self.report:
            row = dict(case=name, seed=seed, platform=platform, depth=depth, called=e.called_depth,
                       noisy=noisy, lof=lof, ambiguous=e.local_ambiguous, fwd=strand[0], rev=strand[1],
                       exact_clusters=len(exact), exact_peak=peak, shared_events=len(shared),
                       event_peak=event_peak, pooled_veto=int(detail["local_pooled_veto"]),
                       exact_veto=int(detail["local_exact_veto"]), event_veto=int(detail["local_event_veto"]),
                       expected=expected, observed=decision.label, reason_code=decision.reason_code,
                       policy_block=block, status="PASS",
                       fixtures=",".join(f"{self._testMethodName}/{self.inputs[id(v)]}" for v in evidence))
            with Path(self.report).open("a", newline="", encoding="utf8") as f:
                w = csv.DictWriter(f, fieldnames=list(row), delimiter="\t", lineterminator="\n")
                if not f.tell():
                    w.writeheader()
                w.writerow(row)
        return e

    def test_shared_event_survives_sequence_fragmentation(self):
        for seed in (20261213, 20261216):
            for platform, n, support, event, noise in (
                ("ont", 40, (3, 3), "I", "snp"),
                ("ont", 40, (2, 4), "D", "snp"),
                ("ont", 40, (9, 9), "I", "snp"),
                ("ont", 40, (4, 4), "I", "slip"),
                ("ont", 40, (0, 10), "I", "snp"),
                ("hifi", 60, (2, 1), "D", "snp"),
                ("hifi", 60, (9, 0), "I", "snp"),
                (fx.WGS, 60, (1, 2), "I", "snp"),
            ):
                name = f"{platform}_{event}_{noise}_{support[0]}F_{support[1]}R"
                with self.subTest(case=name, seed=seed):
                    e = self.evaluate(name, platform, fragmented(support, seed, event, noise),
                                      expected=ABSTAIN, block=LOCAL, event_veto=True,
                                      support=support, seed=seed, depth=n)
                    self.assertEqual(len(e.local_event_clusters), 1 + (sum(support) if noise == "slip" else 0))

    def test_unfragmented_exact_veto(self):
        support = (3, 3)
        self.evaluate("intact_recurrent", "ont", fragmented(support, 71, "I", "none"),
                      expected=ABSTAIN, block=LOCAL, exact_veto=True, event_veto=True, support=support, seed=71)

    def test_subthreshold_events(self):
        for platform, n, support in (("ont", 40, (3, 2)), ("ont", 40, (1, 5)),
                                     ("ont", 40, (0, 9)), ("hifi", 40, (1, 1)),
                                     ("hifi", 60, (8, 0)), (fx.WGS, 40, (1, 1))):
            name = f"below_{platform}_{support[0]}F_{support[1]}R"
            with self.subTest(case=name):
                self.evaluate(name, platform, fragmented(support, 83, "I", "snp"), expected=ERROR,
                              support=support, seed=83, depth=n)

    def test_independent_slips_do_not_override_other_guards(self):
        for group, events in (("same_position", [(-5, base) for base in "ACGT"]),
                              ("same_insert", [(k, "G") for k in (-9, -8, -6, -4)])):
            # 8/40 in aggregate would trigger the old 15% ONT guard.
            dispersed = [fragment(2*i+s, bool(s), k, base, left=fx.LEFT)
                         for i,(k,base) in enumerate(events) for s in (0,1)]
            for expected, block, lof, noisy in (
                (ERROR, "", 0, 0),
                (ABSTAIN, "BOTH_STRANDS_LOF_VETO", 4, 0),
                (ABSTAIN, "EXCESSIVE_NOISY_FRACTION", 0, 13),
                (t.HETEROZYGOUS_LOF, "", 20, 0),
            ):
                name = group + "_" + (block or expected)
                with self.subTest(case=name):
                    self.evaluate(name, "ont", dispersed, expected=expected, block=block, left=fx.LEFT,
                                  lof=lof, noisy=noisy)


if __name__ == "__main__":
    unittest.main()
