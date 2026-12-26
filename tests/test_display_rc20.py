"""Independent geometry and workflow checks for the final display budget."""
from copy import deepcopy
from csv import DictReader
import json
from pathlib import Path
import random
import subprocess
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

from synteny_plot.display_budget import _credits, select_blocks
from synteny_plot.filters import apply_drawing_caps, drawing_rank


ROOT = Path(__file__).resolve().parents[1]


def block(i, start, length, upper="A", lower="B", sign="+", pair=0, **kw):
    result = dict(pair=pair, upper=upper, lower=lower, upperStart=start, upperEnd=start+length,
                  lowerStart=start, lowerEnd=start+length, strand=sign, identity=1.,
                  mapq=60, alnLen=length, cigar=str(length)+"M", alignmentId=str(i))
    result.update(kw)
    return result


def settings(**kw):
    args = dict(block=True, block_limit=10000, max_blocks=0, auto_tune_paf=True,
                cap_to_target_blocks=False, target_blocks_per_pair=0, target_blocks=0,
                block_strategy="coverage")
    args.update(kw)
    return SimpleNamespace(**args)


class Selection(unittest.TestCase):
    def test_directional_credit_matches_base_by_base_oracle(self):
        rng = random.Random(5231)
        for _ in range(120):
            paths, counts, expected, rows = [], [], [], []
            seen = set()
            for i in range(16):
                sign = rng.choice("+-")
                upper = rng.choice("AC")
                start = rng.randrange(6)
                seq = []
                x, y = start, rng.randrange(6) + (100 if sign == "-" else 0)
                values = set()
                for _ in range(rng.randint(1, 5)):
                    n = rng.randint(1, 5)
                    seq.append((sign, y-x if sign == "+" else y+x, x, x+n))
                    for _ in range(n):
                        values.add((upper, sign, x, y))
                        x += 1
                        y += 1 if sign == "+" else -1
                    x += rng.randrange(3)
                    y += rng.randrange(3) * (1 if sign == "+" else -1)
                paths.append(tuple(seq if i % 2 else reversed(seq)))
                counts.append(len(values))
                rows.append(block(i, start, x-start, upper=upper, sign=sign))
                expected.append(len(values-seen))
                seen.update(values)
            self.assertEqual(expected, _credits(rows, paths, counts))

    def test_duplicate_and_proxy(self):
        rows = [block(0, 0, 100), block(1, 0, 100), block(2, 200, 70)]
        self.assertEqual(select_blocks(rows, 2, protected_ids={"1"}), [rows[1], rows[2]])
        for row in rows:
            del row["cigar"]
        self.assertEqual(select_blocks(rows, 2), [rows[0], rows[2]])
        self.assertIs(select_blocks(rows, 0), rows)
        self.assertIs(select_blocks(rows, 3), rows)
        with self.assertRaises(ValueError):
            select_blocks(rows, -1)

    def test_tiny_limits_weak_axis_and_determinism(self):
        rows = [block(0, 0, 100), block(1, 300, 80), block(2, 600, 10, "C", "D"),
                block(3, 700, 3, "E", "B", mapq=255), block(4, 800, 2, sign="-")]
        before = deepcopy(rows)
        for k in (1, 2, 3):
            expected = [rows[i] for i in (0, 2, 3)[:k]]
            self.assertEqual(expected, select_blocks(rows, k))
            self.assertEqual(expected, select_blocks(rows[::-1], k))
        self.assertEqual(rows, before)

    def test_directional_representative_budget(self):
        rows = [block(i, i*200, 100) for i in range(20)]
        reverse = block(21, 0, 5, sign="-")
        rows.append(reverse)
        self.assertNotIn(reverse, select_blocks(rows, 15))
        self.assertIn(reverse, select_blocks(rows, 16))
        reverse["pafType"] = "S"
        self.assertNotIn(reverse, select_blocks(rows, 16))

    def test_composition_and_global_budget(self):
        rows = [block(10*j+i, i*200, 100-20*j, pair=j) for i in range(5) for j in range(3)]
        for strategy in ("length", "coverage"):
            self.assertIs(apply_drawing_caps(rows, settings(block_strategy=strategy), 4), rows)
            for total in (1, 2, 3, 4, 6, 7, 12):
                args = settings(block_limit=4, target_blocks_per_pair=3, target_blocks=7,
                                cap_to_target_blocks=True, max_blocks=total, block_strategy=strategy)
                kept = apply_drawing_caps(rows, args, 4)
                self.assertEqual(len(kept), min(total, 7))
                self.assertEqual(kept, apply_drawing_caps(rows[::-1], args, 4))
                if strategy == "coverage":
                    self.assertEqual(len({b["pair"] for b in kept}), min(3, total))
        args = settings(block=False, block_strategy="length", max_blocks=2)
        self.assertEqual(apply_drawing_caps(rows, args, 4), sorted(rows, key=drawing_rank)[:2])
        with self.assertRaises(ValueError):
            apply_drawing_caps(rows, settings(block_strategy="unknown"), 4)

    def test_default_count(self):
        rows = [block(i, 2*i, 1) for i in range(10001)]
        self.assertEqual(len(apply_drawing_caps(rows, settings(block_strategy="length"), 2)), 10000)


class Command(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def invoke(self, *args, ok=True):
        r = subprocess.run([sys.executable, "-B", str(ROOT/"AutoKaryoScope.py"), *args],
                           cwd=self.root, capture_output=True, text=True, timeout=90)
        self.assertEqual(r.returncode == 0, ok, r.stderr)
        return r

    def config(self, *args):
        return json.loads(self.invoke(*args, "--print-effective-config").stdout)["parameters"]

    def test_default_overrides_and_validation(self):
        x = self.config()
        self.assertEqual([x[k]["value"] for k in ("block", "block_limit", "block_strategy",
                         "asa_method", "guided_local_recovery")],
                         [True, 10000, "length", "synteny-guided", "off"])
        p = self.root / "settings.json"
        p.write_text(json.dumps({"parameters":dict(block=False, block_limit=17, block_strategy="coverage")}))
        a = self.config("--config", str(p))
        self.assertFalse(a["block"]["value"])
        self.assertFalse(a["block_limit"]["active"])
        self.assertFalse(a["block_strategy"]["active"])
        b = self.config("--config", str(p), "-block", "--block-limit", "5")
        self.assertTrue(b["block"]["value"])
        self.assertEqual(b["block"]["source"], "command_line")
        self.assertEqual(b["block_limit"]["value"], 5)
        self.assertEqual(b["block_strategy"]["value"], "coverage")
        p.write_text(json.dumps({"parameters":{"block":True}}))
        c = self.config("--config", str(p), "--no-block", "--max-blocks", "1")
        self.assertFalse(c["block"]["value"])
        self.assertTrue(c["block_strategy"]["active"])
        for bad in (["--block-limit", "0"], ["--no-block", "--block-limit", "-1"],
                    ["--block-strategy", "other"]):
            self.invoke(*bad, "--print-effective-config", ok=False)
        p.write_text(json.dumps({"parameters":{"block_strategy":"other"}}))
        self.invoke("--config", str(p), "--print-effective-config", ok=False)

    def test_full_table_and_drawing_summary(self):
        ex = ROOT/"examples"
        common = [str(ex/"A.fai"), str(ex/"B.fai"), "--pafs", str(ex/"AB.paf"), "-o", "."]
        for manual in (False, True):
            flags = ["--no-auto-tune-paf", "--min-pair-aln", "0", "--min-block", "1",
                     "--min-identity", "0", "--min-mapq", "0"] if manual else []
            self.invoke(*common, *flags, "--no-block", "--prefix", "full")
            full = (self.root/"full.filtered_blocks.tsv").read_bytes()
            self.assertEqual(full, (self.root/"full.all_filtered_blocks.tsv").read_bytes())
            self.invoke(*common, *flags, "--block-strategy", "coverage", "--block-limit", "1", "--prefix", "small")
            self.assertEqual(full, (self.root/"small.all_filtered_blocks.tsv").read_bytes())
            with (self.root/"small.drawing_summary.tsv").open() as f:
                summary, = DictReader(f, delimiter="\t")
            self.assertEqual(summary["drawn"], "1")
            self.assertEqual(int(summary["hidden"]), len(full.splitlines())-2)
            self.assertEqual(int(summary["protected_hidden"]),
                             int(summary["protected"])-int(summary["protected_drawn"]))
            info = json.loads((self.root/"small.run_manifest.json").read_text())
            self.assertEqual(info["drawing"]["strategy"], "coverage")
            self.assertEqual(info["drawing"]["pairs"][0]["drawn"], 1)
            self.assertEqual(info["drawing"]["pairs"][0]["proxy_filtered"], 0)

    def test_new_product_names_protect_existing_inputs(self):
        ex = ROOT/"examples"
        for suffix in ("all_filtered_blocks.tsv", "drawing_summary.tsv"):
            path = self.root / ("x."+suffix)
            path.write_bytes((ex/"AB.paf").read_bytes())
            r = self.invoke(str(ex/"A.fai"), str(ex/"B.fai"), "--pafs", str(path),
                            "--prefix", "x", "-o", ".", ok=False)
            self.assertIn("previous output", r.stderr)
            self.assertEqual(path.read_bytes(), (ex/"AB.paf").read_bytes())
            self.assertFalse((self.root/"x.run_manifest.json").exists())
