"""Regression tests for placement ties and independent drawing limits."""
import csv
from itertools import permutations
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

from synteny_plot.asa import RETENTION_METHODS, deduplicate, ensure_alignment_ids, run_asa
from synteny_plot.autotune import _dominant_alignment_initial_state, auto_tune_paf_filters
from synteny_plot.filters import apply_drawing_caps
from synteny_plot.paf import parse_paf_for_pair
from synteny_plot.reports import (write_auto_tune_report, write_partner_pruning_report,
                                  write_dropped_partner_blocks_tsv, write_preset_selection_report)


def row(start, length=3_000_000, strand="+", kind="P", mapq=60):
    coords = [20_000_000, start, start + length]
    fields = ["lower", *coords, strand, "upper", *coords, length, length, mapq,
              f"cg:Z:{length}="]
    if kind:
        fields.append("tp:A:" + kind)
    return "\t".join(map(str, fields))


def parse(lines):
    with TemporaryDirectory() as tmp:
        paf = Path(tmp) / "input.paf"
        paf.write_text("\n".join(lines) + "\n")
        return parse_paf_for_pair(paf, {"upper": 20_000_000}, {"lower": 20_000_000},
                                  0, "upper", "lower", retain_asa_geometry=True)


def settings(**kwargs):
    defaults = dict(block=False, block_limit=2, auto_tune_paf=True,
                    cap_to_target_blocks=False, target_blocks=0,
                    target_blocks_per_pair=0, max_blocks=0)
    return SimpleNamespace(**{**defaults, **kwargs})


class PlacementTies(unittest.TestCase):
    def test_constraints_and_protection_do_not_depend_on_line_numbers(self):
        rows = [row(0), row(8_000_000), row(12_000_000)]
        for strand in "+-":
            for labels in permutations(["P", "S", None]):
                local = [row(4_000_000, 200_000, strand, kind) for kind in labels]
                for order in (rows + local, local + rows[::-1]):
                    blocks = parse(order)
                    for method in RETENTION_METHODS:
                        kept, params, *_ = run_asa(blocks, settings(block=True), method=method)
                        self.assertEqual(sorted((b["upperStart"], b["strand"], b["pafType"]) for b in kept),
                                         [(0, "+", "P"), (4_000_000, strand, "P"),
                                          (8_000_000, "+", "P"), (12_000_000, "+", "P")])
                        self.assertEqual(set(params["local_protection"]["protected_alignment_ids"]),
                                         {b["alignmentId"] for b in kept})
                        self.assertEqual(len(apply_drawing_caps(kept, settings(block=True), 2)), 2)

    def test_quality_precedes_type_and_unavailable_mapq_is_last(self):
        for mq1, mq2, expected in [(60, 60, "P"), (60, 255, "P"), (0, 255, "P"),
                                    (255, 0, "S"), (20, 60, "S")]:
            rows = [row(0, kind="P", mapq=mq1), row(0, kind="S", mapq=mq2)]
            for order in permutations(rows):
                kept, removed = deduplicate(parse(order))
                self.assertEqual([b["pafType"] for b in kept], [expected])
                self.assertEqual(len(removed), 1)

    def test_unlabelled_before_secondary_and_direction_preserved(self):
        for order in permutations([row(0, kind=None), row(0, kind="S"), row(0, strand="-")]):
            kept, _ = deduplicate(parse(order))
            self.assertEqual({(b["strand"], b.get("pafType")) for b in kept},
                             {("+", None), ("-", "P")})

    def test_generated_ids_and_endpoint_proxies(self):
        blocks = parse([row(0, kind="S"), row(0)])
        for block in blocks:
            for key in ("alignmentId", "pafLine", "asaGeometry", "_asa_segments"):
                block.pop(key)
        self.assertEqual(ensure_alignment_ids(blocks), ensure_alignment_ids(blocks[::-1])[::-1])
        kept, _ = deduplicate(ensure_alignment_ids(blocks))
        self.assertEqual([b["pafType"] for b in kept], ["P"])

    def test_tied_partner_and_representative_are_stable(self):
        raw = parse([row(4_000_000), row(0)])
        grid = [dict(b, upper=u, lower=l) for b in raw for u in ("A", "B") for l in ("X", "Y")]
        state = _dominant_alignment_initial_state(grid)
        self.assertEqual(state, _dominant_alignment_initial_state(grid[::-1]))
        self.assertEqual(len(state["dominant_chr_pair_keys"]), 3)


class DrawingCaps(unittest.TestCase):
    def setUp(self):
        self.rows = parse([row(i * 4_000_000) for i in range(4)])
        self.multi = self.rows + [dict(b, pair=1) for b in self.rows]

    def test_block_mode_per_pair_and_global_limits_compose(self):
        for auto in (True, False):
            args = settings(auto_tune_paf=auto, block=True)
            drawn = apply_drawing_caps(self.multi, args, 3)
            self.assertEqual([b["pair"] for b in drawn], [0, 0, 1, 1])
            self.assertEqual(drawn, apply_drawing_caps(self.multi[::-1], args, 3))
            args.max_blocks = 3
            self.assertEqual(len(apply_drawing_caps(self.multi, args, 3)), 3)
        self.assertEqual(len(self.multi), 8)

    def test_targets_require_opt_in_and_zero_disables_each_limit(self):
        for total, pair, expected in [(0, 0, 8), (0, 2, 4), (3, 0, 3), (100, 2, 4), (2, 3, 2)]:
            args = settings(target_blocks=total, target_blocks_per_pair=pair)
            self.assertEqual(len(apply_drawing_caps(self.multi, args, 3)), 8)
            args.cap_to_target_blocks = True
            self.assertEqual(len(apply_drawing_caps(self.multi, args, 3)), expected)
            args.max_blocks = 1
            self.assertEqual(len(apply_drawing_caps(self.multi, args, 3)), 1)

    def test_guided_cap_applies_after_search(self):
        args = settings(block=True)
        a = auto_tune_paf_filters(self.rows, args)[0]
        b = auto_tune_paf_filters(self.rows[::-1], args)[0]
        self.assertEqual(len(a), 4)
        self.assertEqual(a, b)
        self.assertEqual(len(apply_drawing_caps(a, args, 2)), 2)


class ConstrainedReports(unittest.TestCase):
    def table(self, writer, *args):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "report.tsv"
            writer(*args, path)
            with path.open() as f:
                return list(csv.DictReader(f, delimiter="\t"))

    def test_partner_counts_and_feasible_selection_report(self):
        raw = parse([row(0), row(0), row(4_000_000, 200_000, "-"), row(8_000_000)])
        for method in RETENTION_METHODS:
            out, params, history, _, _, _, report, before = run_asa(
                raw, settings(target_blocks=50), method=method)
            pair, = self.table(write_partner_pruning_report, report)
            self.assertEqual([pair[k] for k in ("upperGenome", "lowerGenome", "block_count",
                                                "aln_sum", "upper_block_rank", "lower_block_rank",
                                                "partner_cap_mode", "exact_union_bp")],
                             ["upper", "lower", "3", "6200000", "1", "1", "soft_support", "6200000"])
            trials = self.table(write_auto_tune_report, history)
            winner, = [x for x in trials if x["selected"] == "1"]
            self.assertEqual(int(winner["round"]), params["selected_candidate"])
            self.assertEqual([winner[k] for k in ("asa_method", "raw_blocks", "canonical_blocks",
                                                   "blocks_before_partner_prune", "blocks", "feasible",
                                                   "local_protected_count", "local_missing_count",
                                                   "target_reached", "block_target_reached")],
                             [method, "4", "3", str(len(before)), str(len(out)), "1", "3", "0", "1", "0"])
            self.assertEqual(float(winner["minimum_retention"]), params["minimum_retention"])
            self.assertTrue(all(r["proposal"] and r["coverage"] for r in trials))
            preset, = self.table(write_preset_selection_report,
                                 [dict(best_params=params, blocks=out, target_blocks=50, selected=True)], "")
            self.assertEqual(preset["block_target_reached"], "0")
            self.assertEqual(preset["asa_method"], method)

    def test_weak_partner_and_fallback_reports_match_actual_output(self):
        # Weak A-Y is covered on both axes by A-X and B-Y. A strict retention
        # floor forces fallback to retain all three, bypassing soft pruning.
        raw = parse([row(0), row(0), row(100_000, 100_000)])
        raw[1].update(upper="B", lower="Y")
        raw[2].update(lower="Y")
        for rho, fallback in ((.95, False), (1., True)):
            out, params, history, _, _, drops, report, _ = run_asa(
                raw, settings(asa_retention=rho), method="information-constrained")
            self.assertEqual(params["fallback_to_input"], fallback)
            self.assertEqual(len(out), 3 if fallback else 2)
            pairs = self.table(write_partner_pruning_report, report)
            weak, = [r for r in pairs if r["upper"] == "upper" and r["lower"] == "Y"]
            self.assertEqual(weak["status"], "kept" if fallback else "dropped")
            self.assertEqual(weak["upper_block_rank"], "2")
            if fallback:
                self.assertFalse(drops)
                self.assertEqual(weak["reason"], "constraint_fallback")
                trial = self.table(write_auto_tune_report, history)[-1]
                self.assertEqual((trial["fallback_to_input"], trial["selected"], trial["local_protection_status"]),
                                 ("1", "1", "pass"))
            else:
                drop, = self.table(write_dropped_partner_blocks_tsv, drops)
                self.assertEqual(drop["chr_pair_block_count"], "1")
                self.assertEqual(drop["chr_pair_aln_sum"], "100000")


if __name__ == "__main__":
    unittest.main()
