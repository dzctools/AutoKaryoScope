import unittest

from synteny_plot.sv import detect_all_sv, detect_fragment_inversions, detect_inversions


def block(i, strand, *, aln=300_000):
    return dict(pair=0, upper="ref", lower="qry", upperStart=i * 300_000,
                upperEnd=(i + 1) * 300_000, lowerStart=i * 300_000,
                lowerEnd=(i + 1) * 300_000, upperLen=10_000_000,
                lowerLen=10_000_000, strand=strand, alnLen=aln,
                mapq=60, pafType="P")


class GithubInversionRegression(unittest.TestCase):
    def test_large_run_matches_github_threshold_and_support(self):
        blocks = [block(i, "+") for i in range(6)] + [block(i + 6, "-") for i in range(5)]
        events = detect_inversions(blocks)
        self.assertEqual(len(events), 1)
        event = events[0]
        self.assertEqual((event.sv_type, event.ref_pos, event.size, len(event.support_blocks)),
                         ("INV", 1_800_000, 1_500_000, 5))
        self.assertEqual([b["upperStart"] for b in event.support_blocks],
                         [1_800_000, 2_100_000, 2_400_000, 2_700_000, 3_000_000])

    def test_fragment_run_is_below_one_mb_but_keeps_all_support(self):
        blocks = [block(i, "+") for i in range(3)] + [block(i + 3, "-") for i in range(3)]
        events = detect_fragment_inversions(blocks)
        self.assertEqual(len(events), 1)
        self.assertEqual((events[0].sv_type, events[0].ref_pos, len(events[0].support_blocks)),
                         ("FRAG_INV", 900_000, 3))

    def test_all_sv_directly_calls_each_negative_block(self):
        blocks = [block(i, "+") for i in range(6)] + [block(i + 6, "-") for i in range(5)]
        events = detect_all_sv(blocks, min_mapq=20, min_gap_size=1_000_000,
                               min_fusion_size=1_000_000)
        self.assertEqual([e.sv_type for e in events].count("INV"), 5)
        self.assertFalse(any(e.sv_type == "INV_LIKE" for e in events))

    def test_inversion_input_can_be_retained_without_switching_noninv_input(self):
        filtered = [block(i, "+") for i in range(6)]
        retained = filtered + [block(i + 6, "-") for i in range(5)]
        events = detect_all_sv(filtered, inversion_blocks=retained, min_mapq=20,
                               min_gap_size=1_000_000, min_fusion_size=1_000_000)
        self.assertEqual([(e.sv_type, len(e.support_blocks)) for e in events], [("INV", 1)] * 5)


if __name__ == "__main__":
    unittest.main()
