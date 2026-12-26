"""Regression checks for pre-display filtering and the fixed convenience entry."""
from contextlib import redirect_stdout, redirect_stderr
from io import StringIO
import json
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest
from unittest.mock import patch

from synteny_plot import asa, cli, ml_filter

BASE = Path(__file__).resolve().parents[1]


def block(start, n=100, *, strand="+", tp="P", mq=60, exact=True, lower="B", offset=0):
    row = dict(pair=0, upperGenome="a", lowerGenome="b", upper="A", lower=lower, upperStart=start, upperEnd=start+n,
               lowerStart=start+offset, lowerEnd=start+offset+n, upperLen=100000,
               lowerLen=100000, strand=strand, identity=1., alnLen=n, mapq=mq, pafType=tp)
    if exact:
        row["cg"] = f"{n}M"
    return row


def run(rows, method="ml", **args):
    return asa.run_asa(rows, SimpleNamespace(**args), method=method, seed=0)


def ids(rows):
    return [b["alignmentId"] for b in rows]


class Evidence(unittest.TestCase):
    def test_constant_features_and_nonconvergence(self):
        rows = [block(i*200) for i in range(10)]
        a = run(rows)
        self.assertEqual(a[1]["ml"]["model"]["status"], "constant_features")
        self.assertEqual(len(a[0]), 10)
        b = run(rows, protection="target-first")
        self.assertEqual(len(b[0]), 8)
        self.assertTrue(b[1]["ml"]["cluster_fallback"])
        self.assertEqual(b[1]["ml"]["unclustered_removed"], 2)
        self.assertEqual(len(b[1]["ml"]["below_95"]), 3)
        self.assertEqual(b[1]["ml"]["relaxed_deletions"], 2)
        with patch.object(ml_filter, "_fit", return_value=({"status": "no_convergence"}, [])) as fit:
            self.assertEqual(len(run(rows)[0]), 10)
            self.assertEqual(len(run(rows, protection="target-first")[0]), 8)
            self.assertEqual(fit.call_args.kwargs["max_iter"], 256)
        with patch.object(ml_filter, "_fit", side_effect=ValueError("unexpected")):
            with self.assertRaisesRegex(ValueError,"unexpected"):
                run(rows, protection="target-first")

    def test_repeated_witnesses_and_joint_removal(self):
        rows = [block(0, 1000), block(2000, 300), block(2001, 299), block(2002, 298)]
        kept, params, *_ = run(rows, "coverage-greedy", min_reduction=1.)
        self.assertGreaterEqual(params["minimum_retention"], .95)
        self.assertTrue(any(r["upperStart"] >= 2000 for r in kept))
        self.assertFalse(params["coverage_greedy"]["target_met"])
        self.assertLess(len(kept), 4)

    def test_nested_geometry_and_budget_oracle(self):
        rng = random.Random(228)
        for _ in range(12):
            rows = [block(rng.randrange(60), rng.randrange(5, 23), offset=rng.randrange(3))
                    for _ in range(32)]
            def coordinates(items):
                return {(i, i+r["lowerStart"]-r["upperStart"]) for r in items
                        for i in range(r["upperStart"],r["upperEnd"])}
            for method in ("ml", "coverage-greedy"):
                kept = run(rows,method,min_reduction=.7)[0]
                left, right = coordinates(kept), coordinates(rows)
                self.assertGreaterEqual(len(left)/len(right),.95)
                for i in (0, 1):
                    self.assertGreaterEqual(len({p[i] for p in left})/len({p[i] for p in right}),.95)

    def test_fixed_evidence_and_strict_protection(self):
        rows = [block(0, 10000), block(11000), block(11300,strand="-"),
                block(12000,strand="-"), block(13000,lower="C",mq=255),
                block(13300,exact=False)]
        for policy in ("balanced", "strict", "target-first"):
            kept, params, *_ = run(rows, protection=policy, min_reduction=1)
            self.assertTrue({0,11300,12000,13000,13300} <= {r["upperStart"] for r in kept})
            self.assertFalse(params["ml"]["target_met"])
            self.assertEqual(params["ml"]["model"]["unknown_mapq"], 1)
            if policy == "strict":
                self.assertEqual(len(kept),6)
                self.assertFalse(params["ml"]["old_K_lost"])

    def test_model_and_plots_are_independent(self):
        rows = [block(i*1000, 300-i*10, tp="S" if i%3 else "P") for i in range(20)]
        a = run(rows, min_reduction=.5)
        b = run(rows[::-1], min_reduction=.5, block=True, block_limit=1,
                max_blocks=2, block_strategy="coverage")
        self.assertEqual(ids(a[0]),ids(b[0]))
        self.assertEqual(a[1]["ml"],b[1]["ml"])
        self.assertEqual(a[1]["ml"]["model"]["status"],"fit")
        self.assertGreater(a[1]["ml"]["low_removed"],0)
        self.assertGreater(a[1]["ml"]["skipped_paired"],0)

    def test_empty_proxy_and_minimum(self):
        rows = [block(100,70),block(300,20,exact=False)]
        for m in ("ml","none","coverage-greedy","coordinate","greedy","random"):
            result = run(rows,m,asa_min_block_explicit=True,min_block=71,optimizer_rounds=2)
            self.assertFalse(result[0])
            self.assertEqual(result[1]["admission"]["status"], "empty_admission")
        self.assertEqual(len(run(rows,"none")[0]),2)
        self.assertEqual(len(run(rows,"ml",protection="target-first",min_reduction=1.)[0]),2)

    def test_asa_alias_and_alternative_search_replay(self):
        rows = [block(i*1000,200+i) for i in range(11)]
        self.assertEqual(ids(run(rows, "asa")[0]),ids(run(rows, "synteny-guided")[0]))
        for m in ("greedy","random","coordinate"):
            a=run(rows,m,optimizer_rounds=8)
            b=run(rows[::-1],m,optimizer_rounds=8)
            self.assertEqual(ids(a[0]),ids(b[0]))
            self.assertEqual(a[1]["asa_method"],m)
            if m != "greedy":
                self.assertIn("search_grid",a[1])
                self.assertLessEqual(len(a[2]),10)

    def test_non_clustering_selector(self):
        rows=[block(0,10000)] + [block(12000+i*300,i+10) for i in range(12)]
        with patch.object(ml_filter, "_fit", side_effect=AssertionError):
            kept, params, *_ = run(rows,"coverage-greedy")
        self.assertEqual(len(kept),10)
        self.assertFalse(params["coverage_greedy"]["uses_clustering"])
        self.assertNotIn("ml",params)
        self.assertEqual(len(run(rows+rows,"none")[0]),26)


class Selection(unittest.TestCase):
    def config(self,*argv):
        s=StringIO()
        with redirect_stdout(s),redirect_stderr(StringIO()),patch.object(
                sys,"argv",["AutoKaryoScope",*argv,"--print-effective-config"]):
            cli.main()
        return json.loads(s.getvalue())["parameters"]

    def test_bad_combinations(self):
        for argv in (["--filter-method","asa","--asa-method","full"],
                     ["--filter-method","ml","--max-partners-per-chr","4"],
                     ["--filter-method","none","--min-mapq","1"],
                     ["--filter-method","coverage-greedy","--protection","target-first"],
                     ["--filter-method","ml","--min-reduction","1.1"],
                     ["--filter-method","greedy","--guided-local-recovery"],
                     ["--min-reduction",".5"],["--protection","strict"]):
            with self.subTest(argv=argv), self.assertRaises(SystemExit):
                self.config(*argv)

    def test_json_precedence(self):
        with TemporaryDirectory() as d:
            p=Path(d)/"c.json"
            p.write_text('{"parameters":{"asa_method":"full","block":false}}')
            for argv,method in (([], "information-constrained"),(["--filter-method","ml"],"ml"),
                                (["--no-auto-tune-paf"],"manual"),(["--auto-tune-paf"],"information-constrained")):
                q=self.config("--config",str(p),*argv)
                self.assertEqual(q["filter_method"]["value"],method)
                self.assertFalse(q["block"]["value"])
            p.write_text('{"parameters":{"filter_method":"ml","min_reduction":0.5,"protection":"strict"}}')
            self.assertEqual(self.config("--config",str(p))["min_reduction"]["value"],.5)

    def test_preset_wrapper(self):
        cmd=[sys.executable,str(BASE/"AutoKyS20")]
        result=subprocess.run(cmd+["--print-effective-config"],capture_output=True,check=True)
        q=json.loads(result.stdout)["parameters"]
        self.assertEqual((q["filter_method"]["value"],q["min_reduction"]["value"],q["block"]["value"]),
                         ("coverage-greedy",.2,False))
        for flag in ("--block","--config=x","--filter-method=ml","-bl","--max-blocks=1"):
            self.assertNotEqual(subprocess.run(cmd+[flag],capture_output=True).returncode,0)
