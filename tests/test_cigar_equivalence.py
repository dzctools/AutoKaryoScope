"""Check directed CIGAR coordinates against an independent small per-base walk."""
import random
import unittest

from synteny_plot.asa import cigar_segments


class CigarGeometry(unittest.TestCase):
    def test_mixed_operations_both_axes_and_strands(self):
        rng = random.Random(1977)
        for case in range(200):
            ops = [(rng.randint(1, 12), rng.choice("M=XIDN"))
                   for _ in range(25)] + [(3, "="), (4, "X"), (2, "M")]
            text = "".join(f"{n:02d}{op}" for n, op in ops)
            tlen = sum(n for n, op in ops if op != "I")
            qlen = sum(n for n, op in ops if op in "M=XI")
            columns = sum(n for n, op in ops if op != "N")
            for strand in "+-":
                for swap in (False, True):
                    block = dict(strand=strand, alnLen=columns)
                    target, query = ("lower", "upper") if swap else ("upper", "lower")
                    block[target + "Start"], block[target + "End"] = 13, 13 + tlen
                    block[query + "Start"], block[query + "End"] = 51, 51 + qlen
                    runs = cigar_segments(block, cigar="cg:Z:" + text, reversed_roles=swap)
                    expected = []
                    t, q = 13, (51 if strand == "+" else 50 + qlen)
                    for n, op in ops:
                        for _ in range(n):
                            if op in "M=X":
                                expected.append((q, t) if swap else (t, q))
                            if op != "I":
                                t += 1
                            if op in "M=XI":
                                q += 1 if strand == "+" else -1
                    actual = []
                    for sign, offset, start, end in runs:
                        self.assertEqual(sign, strand)
                        actual.extend((x, x + offset if sign == "+" else offset - x)
                                      for x in range(start, end))
                    self.assertEqual(sorted(actual), sorted(expected), (case, strand, swap))
                    self.assertGreaterEqual(runs[-1][3] - runs[-1][2], 9)

    def test_invalid_and_ambiguous_columns(self):
        block = dict(upperStart=3, upperEnd=13, lowerStart=5, lowerEnd=15, strand="-", alnLen=9)
        for cigar in ("0M10M", "x10M", "10Mx", "5M 5M", "10S", "5M0I5M", "10M1", "9M", "10D10I"):
            with self.subTest(cigar=cigar), self.assertRaises(ValueError):
                cigar_segments(block, cigar=cigar)
        for tags in [(), ("nn:i:2",), ("nn:i:1", "nn:i:1"), ("nn:i:a",)]:
            with self.subTest(tags=tags), self.assertRaisesRegex(ValueError, "column count"):
                cigar_segments(block, cigar="2M4=4X", paf_tags=tags)
        self.assertEqual(cigar_segments(block, cigar="2M4=4X", paf_tags=("nn:i:1",)),
                         (("-", 17, 3, 13),))
        self.assertIsNone(cigar_segments(block))
