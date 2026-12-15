import unittest

from synteny_plot.display_policy import project_record
from synteny_plot.sv import detect_all_sv, detect_paf_strand_inversions


def block(i, strand, *, pair=0, upper="ref", lower="qry", aln=100):
    return dict(pair=pair, upper=upper, lower=lower,
                upperStart=i * 100, upperEnd=(i + 1) * 100,
                lowerStart=i * 100, lowerEnd=(i + 1) * 100,
                upperLen=10_000, lowerLen=10_000, strand=strand,
                alnLen=aln, mapq=60, pafType="P", alignmentId=f"aln-{i}")


class DirectPafStrand(unittest.TestCase):
    def test_short_isolated_and_terminal_negative_blocks_are_each_inv(self):
        blocks = [block(0, "-"), block(1, "+"), block(2, "-"), block(3, "+")]
        events = detect_paf_strand_inversions(blocks)
        self.assertEqual(len(events), 2)
        self.assertEqual([e.support_blocks[0]["alignmentId"] for e in events], ["aln-0", "aln-2"])

    def test_all_negative_chromosome_is_direct_inv_and_positive_is_not(self):
        negative = [block(i, "-") for i in range(3)]
        positive = [block(i, "+") for i in range(3)]
        self.assertEqual(len(detect_paf_strand_inversions(negative)), 3)
        self.assertEqual(detect_paf_strand_inversions(positive), [])

    def test_direct_candidate_qualifies_for_display_without_flip(self):
        event = detect_all_sv([block(0, "-")], min_gap_size=1_000_000,
                              min_fusion_size=1_000_000)[0]
        record = project_record(event.to_dict())
        self.assertEqual(record["displayStatus"], "sv")
        self.assertEqual(record["displayType"], "INV")
        self.assertEqual(record["evidence"]["strand"], "-")

    def test_non_inversion_candidate_is_unchanged(self):
        blocks = [block(i, "+") for i in range(2)]
        events = detect_all_sv(blocks, min_gap_size=1_000_000, min_fusion_size=1_000_000)
        self.assertFalse(any(e.sv_type == "INV" for e in events))

    def test_detect_all_sv_uses_one_event_per_negative_final_block(self):
        blocks = [block(i, "-") if i in (0, 3) else block(i, "+") for i in range(5)]
        events = detect_all_sv(blocks, min_gap_size=1_000_000, min_fusion_size=1_000_000)
        inv = [e for e in events if e.sv_type == "INV"]
        self.assertEqual(len(inv), 2)
        self.assertTrue(all(len(e.support_blocks) == 1 for e in inv))


if __name__ == "__main__":
    unittest.main()
