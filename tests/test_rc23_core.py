"""Small counterexamples for the rc23 filtering fixes. All paths are synthetic."""
import csv
from itertools import permutations
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

from synteny_plot import asa, filters, reports


def block(start, n, *, q="Q", u="R", y=None, strand="+", mq=60, tp="P", pair=0):
    if y is None:
        y = start
    return dict(upper=u, lower=q, upperGenome="ref", lowerGenome="query", pair=pair,
                upperStart=start, upperEnd=start+n, lowerStart=y, lowerEnd=y+n,
                upperLen=20_000_000, lowerLen=20_000_000, alnLen=n, identity=1.,
                cg=f"{n}M", mapq=mq, pafType=tp, strand=strand)


def select(rows, method="asa", **options):
    return asa.run_asa(rows, SimpleNamespace(**options), method=method)


class PartnerRanking(unittest.TestCase):
    def test_fragment_count_changes_but_support_does_not(self):
        competitors = [block(8_000_000+i*100_000, 100_000, y=100_000*(i % 2), q=f"Q{i//2+1}") for i in range(8)]
        for count in (1, 2, 4):
            size = 8_000_000 // count
            rows = competitors + [block(i*size, size, q="Y") for i in range(count)]
            for order in (rows, rows[::-1]):
                kept, params, _, _, _, dropped, report, _ = select(order, optimizer_rounds=4)
                self.assertEqual({r["lower"] for r in kept}, {"Q1", "Q2", "Q3", "Y"})
                self.assertEqual({r["lower"] for r in dropped}, {"Q4"})
                self.assertEqual(params["information_metrics"]["exact_union_bp"], 8_600_000)
                long_link = next(r for r in report if r["lower"] == "Y")
                self.assertEqual((long_link["upper_partner_rank"], long_link["partner_support_bp"]), (1, 8_000_000))
                if count == 1:
                    self.assertEqual(long_link["upper_block_rank"], 5)

    def test_minimum_of_unions_not_sum_of_repeated_spans(self):
        rows = [block(0, 500, q="long")]
        rows += [block(i*100, 100, y=0, q="copies", strand="-" if i % 2 else "+") for i in range(10)]
        for order in (rows, rows[::-1]):
            kept, _, report = filters.prune_chr_partners(order, 1)
            self.assertEqual(kept, rows[:1])
            self.assertEqual(filters.keep_top_blocks_by_max_bottom(order, 1), kept)
            weak = filters.filter_blocks_by_dominant_chr_pairs_with_report(
                order, min_pair_blocks=1, weak_pair_ratio=0, max_partners_per_chr=1)
            self.assertEqual(weak[0], kept)
            short = next(r for r in report if r["lower"] == "copies")
            self.assertEqual([short[k] for k in ("upper_union_bp", "lower_union_bp", "partner_support_bp")],
                             [1000, 100, 100])
            self.assertEqual(short["reason"], "upper_partner_rank>1")
        self.assertEqual(len(filters.prune_chr_partners_by_block_count(rows, 1)[0]), 10)

    def test_both_sides_and_name_ties(self):
        rows = [block(0, 100, u="chr10"), block(0, 100, u="chr2")]
        for order in (rows, rows[::-1]):
            self.assertEqual(len(filters.prune_chr_partners(order, 1, "upper")[0]), 2)
            for mode in ("lower", "both"):
                kept, dropped, _ = filters.prune_chr_partners(order, 1, mode)
                self.assertEqual(kept, rows[1:])
                self.assertEqual(dropped[0]["reason"], "lower_partner_rank>1")
            self.assertEqual(filters.prune_chr_partners(order, 0)[0], order)


class Evidence(unittest.TestCase):
    def test_trusted_direction_is_not_a_K_exception(self):
        policies = [(m, p) for m in asa.BUDGET_METHODS for p in ("balanced", "strict")] + [("ml", "target-first")]
        for mq in (20, 60):
            rows = [block(0, 2000), block(900, 100, strand="-", mq=20), block(900, 100, strand="-", mq=mq, tp="S")]
            for order in permutations(rows):
                for m, p in policies:
                    kept, params, *_ = select(order, m, min_reduction=.5, protection=p)
                    minus, = [b for b in kept if b["strand"] == "-"]
                    self.assertEqual((minus["pafType"], minus["mapq"]), ("P", 20))
                    locks = params["local_protection"]
                    self.assertEqual((locks["candidate_count"], locks["budget_lock_count"]), (1, 2))
                    self.assertNotIn(minus["alignmentId"], locks["candidate_alignment_ids"])
                    self.assertIn(minus["alignmentId"], locks["protected_alignment_ids"])
                    self.assertEqual(params["minimum_retention"], 1.)
            kept, _, *_ = select(rows, "ml", asa_min_block_explicit=True, min_block=101)
            self.assertEqual(len(kept), 1)

    def test_redundancy_ratio_excludes_proxies(self):
        proxy = block(0, 200)
        del proxy["cg"]
        self.assertIsNone(asa.information_metrics([proxy])["exact_paired_to_union_ratio"])
        m = asa.information_metrics([block(0, 100), block(1, 100), proxy])
        self.assertEqual((m["exact_paired_bp"], m["exact_union_bp"], m["exact_paired_to_union_ratio"]),
                         (200, 101, 200 / 101))
        rows, params, *_ = select([block(0, 100), proxy], "ml")
        with TemporaryDirectory() as d:
            args = SimpleNamespace(block=False, auto_tune_paf=True, cap_to_target_blocks=False,
                                   max_blocks=0, block_strategy="length")
            locks = params["local_protection"]["protected_alignment_ids"]
            summary, = reports.write_drawing_summary(Path(d)/"sum.tsv", rows, rows, set(locks), args, 2,
                                                      pair_parameters={0: params})
            self.assertEqual([summary[k] for k in ("K_candidates","K_filtered","K_drawn","budget_locks","proxy_locks")],
                             [1, 1, 1, 2, 1])

    def test_direct_and_partner_block_targets(self):
        for m in ("ml", "coverage-greedy", "none", "partner"):
            for target in (0, 1, 2, 1000):
                _, params, history, *_ = select([block(0, 50000)], m, target_blocks=target, optimizer_rounds=2)
                for record in (params, history[-1]):
                    self.assertEqual(record["target_blocks"], target)
                    self.assertEqual(record["block_target_reached"], int(target == 1))

    def test_grid_skips_initial_repeats_before_rescue(self):
        for m in ("coordinate", "random"):
            _, _, history, *_ = select([block(0, 50000)], m, seed=0, optimizer_rounds=200)
            proposals = [tuple(sorted(r["grid_proposal"].items())) for r in history[:-1]]
            self.assertEqual(len(proposals), len(set(proposals)))
            self.assertLessEqual(len(proposals), 201)


class ComparisonScope(unittest.TestCase):
    def test_manual_and_seed_isolation(self):
        with TemporaryDirectory() as d:
            root = Path(d)
            def file(name, text):
                p = root / name
                p.write_text(text)
                return p
            u, l, t = [file(k+".fai", k+"\t20000000\n") for k in "RQT"]
            def line(q, r, x, n, strand="+", mq=60):
                fields = [q, 20000000, x, x+n, strand, r, 20000000, x, x+n,
                          n if strand=="+" else n*98//100, n, mq, "tp:A:P", f"cg:Z:{n}M"]
                return "\t".join(map(str, fields)) + "\n"
            p0 = file("tr.paf", line("R", "T", 0, 1_000_000))
            p1 = file("rq.paf", line("Q", "R", 0, 1_000_000) + line("Q", "R", 7_500_000, 250_000, "-", 19)
                      + line("Q", "R", 8_000_000, 1_000_000))

            def cli(name, genomes, pafs, *flags):
                out = root / name
                proc = subprocess.run([sys.executable, str(Path(__file__).resolve().parents[1]/"AutoKaryoScope.py"),
                                       *genomes, "--pafs", ",".join(map(str,pafs)), *flags,
                                       "--prefix","s","-o",out], capture_output=True, text=True)
                self.assertEqual(proc.returncode, 0, proc.stderr)
                return out
            for seed in (0, 1):
                lengths = []
                for i in (0, 1):
                    out = cli(f"seed{seed}_{i}", [t,u,l][1-i:], [p0,p1][1-i:], "--seed", str(seed))
                    j = json.loads((out / f"s.pair{i}.existing_paf.asa_trace.json").read_text())
                    self.assertEqual(j["seed"], seed)
                    lengths.append(len(j["final_alignment_ids"]))
                self.assertEqual(lengths, [3,3] if seed==0 else [2,2])
            out = cli("manual", [t,u,l], [p0,p1], "--filter-method","manual", "--min-pair-aln","0",
                      "--clean-weak-pairs", "--min-weak-pair-blocks", "2")
            j = json.loads((out/"s.asa_postprocess_trace.json").read_text())
            self.assertEqual(j["method"], "manual")
            self.assertEqual(j["stages"][0]["per_pair_status"], {"0":"rollback_filter_would_remove_all", "1":"applied"})
            with (out/"s.all_filtered_blocks.tsv").open() as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(len(rows),3)
            self.assertTrue(all(b["mapq"]=="60" for b in rows))  # manually excluded 19 stays excluded
