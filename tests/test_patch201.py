"""End-to-end synthetic molecule regressions for the 2.0.1 safety patch."""
import unittest

from frametrace import triage as t
from frametrace.evidence import evidence_dict

if __package__:
    from . import test_phase2_evidence as fx
else:
    import test_phase2_evidence as fx


def flank_slip(name, restore, reverse):
    """Preserve the core vote, with 1I on the left or 1D on the right."""
    left, right = fx.LEFT, fx.RIGHT
    core = "" if restore else "C"
    op = (2, 1) if restore else (0, 1)
    if reverse:
        seq = left + core + right[:6] + right[7:]
        cigar = [(7, len(left)), op, (7, 6), (2, 1), (7, len(right) - 7)]
    else:
        seq = left[:-5] + left[-6] + left[-5:] + core + right
        cigar = [(7, len(left) - 5), (1, 1), (7, 5), op, (7, len(right))]
    return fx.record(name, seq, cigar, reverse)


class Patch201(unittest.TestCase):
    # Reuse the real BAM/BAI writer and per-case export without inheriting tests.
    setUp = fx.Phase2Projection.setUp
    observe = fx.Phase2Projection.observe
    checked = fx.Phase2Projection.checked

    def test_sporadic_flank_slips_preserve_genotypes(self):
        c = fx.candidate()
        for expected, n_restore in [(t.ASSEMBLY_POLISHING_ERROR, 40),
                                    (t.CONFIRMED_TRUE_LOF, 0),
                                    (t.HETEROZYGOUS_LOF, 20)]:
            for slips in (1, 2):
                with self.subTest(expected=expected, slips=slips):
                    evidence = []
                    for platform in ("hifi", "ont"):
                        reads = (fx.votes(c, n_restore, True, platform + "_rescue") +
                                 fx.votes(c, 40 - n_restore, False, platform + "_lof"))
                        reads[0] = flank_slip(platform + "_forward", n_restore > 0, False)
                        if slips == 2:
                            reads[-1] = flank_slip(platform + "_reverse", n_restore == 40, True)
                        ev = self.observe(c, reads, platform)
                        self.assertEqual(ev.called_depth, 40)
                        self.assertEqual(sum(ev.counts["rescue"]), n_restore)
                        self.assertEqual(sum(ev.counts["lof"]), 40 - n_restore)
                        self.assertEqual(ev.local_haplotype_counts["CORE_NET_FRAME_CONFLICT"], slips)
                        self.assertEqual(ev.local_ambiguous, slips)
                        self.assertEqual(evidence_dict(ev)["local_ambiguous_by_strand"], (1, slips - 1))
                        evidence.append(ev)
                    self.checked(expected, evidence[0])
                    if n_restore != 40:
                        self.checked(expected, evidence[1])
                    call = self.checked(expected, *evidence)
                    for stats in call.details["platforms"].values():
                        self.assertEqual(stats["local_ambiguous_by_strand"], (1, slips - 1))
                        self.assertEqual(stats["local_ambiguous_fraction"], slips / 40)
                        self.assertFalse(stats["local_ambiguous_veto"])

    def test_wgs_xa_yields_to_scored_competition(self):
        c = fx.candidate()
        seq = (fx.LEFT + c.ref + fx.RIGHT * 4)[:150]
        xa = "chr2,+100,150M,8;"
        for tags, secondary, source, competing in [
            ({"AS": 150, "XS": 40}, None, "AS_XS", 0),
            ({"AS": 150, "XS": 145}, None, "AS_XS", 1),
            ({"AS": 150, "XS": 0}, None, "AS_XS", 0),
            ({}, None, "XA", 1),
            ({"AS": 150}, None, "XA", 1),
            ({"s1": 150, "s2": 40}, None, "s1_s2", 0),
            ({"s1": 150, "s2": 145}, None, "s1_s2", 1),
            ({"AS": 150}, 40, "secondary_as", 0),
            ({"AS": 150}, 145, "secondary_as", 1),
        ]:
            with self.subTest(tags=tags, secondary=secondary):
                reads = [fx.record("frag", seq, tags={**tags, "XA": xa})]
                if secondary is not None:
                    reads.append(fx.record("frag", seq, tags={"AS": secondary}))
                    reads[-1].is_secondary = True
                ev = self.observe(c, reads, fx.WGS, seq)
                self.assertEqual(ev.competition_sources, {source: 1})
                self.assertEqual(ev.competing, competing)
                self.assertEqual(ev.called_depth, 1 - competing)

    def test_wgs_xa_fallback_is_per_mate(self):
        c = fx.candidate()
        seq = (fx.LEFT + c.ref + fx.RIGHT * 4)[:150]
        tags = {"AS": 150, "XA": "chr2,+100,150M,8;"}
        first = fx.record("pair", seq, tags={**tags, "XS": 40}, mate=1)
        second = fx.record("pair", seq, reverse=True, tags=tags, mate=2)
        for reads in ([first, second], [second, first]):
            ev = self.observe(c, reads, fx.WGS, seq)
            self.assertEqual(ev.competition_sources, {"AS_XS": 1, "XA": 1})
            self.assertEqual((ev.raw_molecules, ev.competing, ev.called_depth), (1, 1, 0))


if __name__ == "__main__":
    unittest.main()
