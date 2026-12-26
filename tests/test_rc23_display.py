"""Coordinate, evidence and drawing scope regressions for the whole-genome viewer."""
import copy
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

from synteny_plot.asa import cigar_segments
from synteny_plot.html_template import HTML_TEMPLATE
from synteny_plot.paf import parse_paf_for_pair
from synteny_plot.refresh_centromeres import load_plot, render_cached_plot
from synteny_plot.sv_import import associate_imported
from synteny_plot.sv_ribbons import _paired_projection_matches

ROOT = Path(__file__).resolve().parents[1]


def event(name, upper, lower):
    return dict(id=name, type="DUP", pair=0,
                ref=dict(chr="r", start=upper[0], end=upper[1]),
                qry=dict(chr="q", start=lower[0], end=lower[1]))


class PairedProjection(unittest.TestCase):
    def test_exact_oracle_per_base_both_roles_and_strands(self):
        # Hand-enumerate the M, = and X columns. I, D and N consume one axis each.
        positions = [(0, 0), (1, 1), (2, 4), (3, 5), (4, 6), (8, 7), (9, 8), (10, 9)]
        for sign in "+-":
            for swapped in (False, True):
                coords = [(20+t, 30+q if sign == "+" else 39-q) for t, q in positions]
                target, query = (20, 31), (30, 40)
                if swapped:
                    coords = [(q, t) for t, q in coords]
                    target, query = query, target
                a, z = target
                c, d = query
                b = dict(upperStart=a, upperEnd=z, lowerStart=c, lowerEnd=d, strand=sign, alnLen=11)
                b["_asa_segments"] = cigar_segments(b, cigar="2=2I2M1X1D2N3=",
                                                     reversed_roles=swapped, paf_nmatch=5)
                for i in range(a, z):
                    for j in range(c, d):
                        for w, h in [(1, 1), (2, 3), (5, 4), (8, 9)]:
                            u, v = min(i+w, z), min(j+h, d)
                            count = sum(i <= x < u and j <= y < v for x, y in coords)
                            expected = 2*count >= max(u-i, v-j)
                            self.assertEqual(_paired_projection_matches(event("e", (i, u), (j, v)), b),
                                             expected, (sign, swapped, i, u, j, v))

    def test_gap_does_not_color_or_mutate_evidence(self):
        with tempfile.TemporaryDirectory() as tmp:
            p = Path(tmp) / "evidence.paf"
            for sign in "+-":
                for mode in ("retained", "manual", "reload", "missing", "invalid"):
                    with self.subTest(sign=sign, mode=mode):
                        tag = {"missing": "", "invalid": "\tcg:Z:60="}.get(mode, "\tcg:Z:1=40I59=")
                        p.write_text(f"q\t100\t0\t100\t{sign}\tr\t100\t0\t60\t60\t100\t60{tag}\n")
                        b, = parse_paf_for_pair(p, {"r"}, {"q"}, 0, "A", "B", 1, 0, 0,
                                                upper_lengths={"r":100}, lower_lengths={"q":100},
                                                retain_asa_geometry=mode != "reload")
                        if mode == "manual":
                            b["_asa_display"] = {"_asa_segments":b.pop("_asa_segments")}
                        gap, true = ((0,50), (50,100)) if sign == "+" else ((50,100), (0,50))
                        events = [event("in_gap", (10,40), gap), event("paired", (10,60), true)]
                        previous = copy.deepcopy((events, b))
                        bundle = {"events":events}
                        associate_imported(bundle, [b], [p])
                        verified = mode not in ("missing", "invalid")
                        expected = {"paired":[b["alignmentId"]]} if verified else {}
                        self.assertEqual(bundle["alignmentLinks"], expected)
                        self.assertEqual(bundle["alignmentLinkPolicy"]["unverifiedIntervalBlocks"], int(not verified))
                        associate_imported(bundle, [], [p], [b])
                        self.assertEqual(bundle["alignmentLinks"], {})
                        self.assertEqual((events, b), previous)


class Display(unittest.TestCase):
    @unittest.skipUnless(shutil.which("node"), "Node required for projection checks")
    def test_clipping_subpixel_and_reversal(self):
        js = HTML_TEMPLATE[HTML_TEMPLATE.index("function mapX("):HTML_TEMPLATE.index("function linkPath(")]
        subprocess.run(["node", "-e", js + """
const assert = require("node:assert/strict");
for (const reversed of [false,true]) {
  const layout = {a:{len:1000000, x0:20, x1:220, reversed}};
  for (const [start,end] of [[0,1],[-4,10],[80,132],[999999,1000010]]) {
    let r=blockIntervalX(layout,"a",start,end);
    let l=Math.max(0,start),h=Math.min(1000000,end);
    let expected=[l,h].map(v=>reversed?220-v/5000:20+v/5000).sort((a,b)=>a-b);
    assert.ok(Math.abs(r.left-expected[0])<1e-9 && Math.abs(r.right-expected[1])<1e-9);
    assert.equal(r.frac,(h-l)/1000000);
  }
  assert.equal(blockIntervalX(layout,"a",1000000,1000001),null);
}
"""], check=True)

    def test_height_and_denominators_survive_cached_rendering(self):
        with tempfile.TemporaryDirectory() as tmp:
            work = Path(tmp)
            ex = ROOT / "examples"
            (work/"C.fai").write_text("chrC\t20000000\n")
            (work/"bc.paf").write_text((ex/"AB.paf").read_text().replace("chrB","chrC").replace("chrA","chrB"))
            cmd = [sys.executable, "-B", str(ROOT/"AutoKaryoScope.py"), str(ex/"A.fai"), str(ex/"B.fai"),
                   "C.fai", "--pafs", f"{ex/'AB.paf'},bc.paf", "--prefix", "p", "--height", "100",
                   "--max-blocks", "1", "--threads", "1", "-o", "."]
            r = subprocess.run(cmd, cwd=work, text=True, capture_output=True, timeout=60)
            self.assertEqual(r.returncode, 0, r.stderr)
            self.assertIn("--height increased", r.stderr)
            data = load_plot(work/"p.multi_synteny.html")
            config = data["CONFIG"]
            self.assertGreaterEqual(config["height"], config["rowYs"][-1] + 170)
            report = json.loads((work/"p.effective_config.json").read_text())["parameters"]["height"]
            self.assertEqual((report["requested"], report["effective"]), (100, config["height"]))
            summary = config["drawingSummary"]
            self.assertEqual([(row["filtered"], row["drawn"]) for row in summary], [(3,1),(3,0)])
            for suffix, count in [("all_filtered_blocks",6),("filtered_blocks",1)]:
                with (work/f"p.{suffix}.tsv").open() as f:
                    self.assertEqual(len(list(csv.DictReader(f,delimiter="\t"))), count)
            copy_path = work/"cached.html"
            copy_path.write_text(render_cached_plot(data))
            self.assertEqual(load_plot(copy_path)["CONFIG"]["drawingSummary"], summary)


class SelectorProvenance(unittest.TestCase):
    def inspect(self, argv, config=None, rejected=False):
        from contextlib import redirect_stdout, redirect_stderr
        from io import StringIO
        from unittest.mock import patch
        from synteny_plot import cli
        output, errors = StringIO(), StringIO()
        with tempfile.TemporaryDirectory() as tmp, redirect_stdout(output), redirect_stderr(errors):
            if config:
                path = Path(tmp)/"config.json"
                path.write_text(json.dumps({"parameters":config}))
                argv = ["--config", str(path), *argv]
            with patch.object(sys, "argv", ["AutoKaryoScope", *argv, "--print-effective-config"]):
                if rejected:
                    with self.assertRaises(SystemExit) as failure:
                        cli.main()
                    self.assertEqual(failure.exception.code, 2)
                    self.assertIn("--", errors.getvalue().splitlines()[-1])
                    return
                cli.main()
        return json.loads(output.getvalue())["parameters"]

    def test_conflicts_within_one_layer(self):
        from synteny_plot.asa import METHODS, FILTER_METHODS
        for key, choices in (("asa_method",METHODS), ("filter_method",FILTER_METHODS)):
            for method in choices:
                arg = "--" + key.replace("_","-")
                switch = "--auto-tune-paf" if method == "manual" else "--no-auto-tune-paf"
                with self.subTest(key=key, method=method):
                    self.inspect([switch, arg, method], rejected=True)
                    self.inspect([f"{arg}={method}", switch], rejected=True)
                    self.inspect([], {key:method,"auto_tune_paf":method == "manual"}, rejected=True)
        self.inspect(["--auto-tune-paf","--no-auto-tune-paf"],rejected=True)

    def test_cross_layer_selector_origin(self):
        config = {"asa_method":"synteny-constrained"}
        actual = self.inspect(["--no-auto-tune-paf"], config)
        self.assertEqual(actual["filter_method"]["effective"], "manual")
        self.assertEqual(actual["asa_method"]["requested"], "synteny-constrained")
        self.assertEqual(actual["asa_method"]["requested_source"], "config.parameters")
        self.assertIsNone(actual["asa_method"]["effective"])
        self.assertFalse(actual["asa_method"]["active"])
        active = self.inspect(["--auto-tune-paf"], config)
        self.assertEqual(active["asa_method"]["effective"], "synteny-constrained")
        guided = self.inspect(["--asa-method","information-constrained"], {"auto_tune_paf":False})
        self.assertEqual(guided["asa_method"]["effective"],"information-constrained")
        self.assertFalse(guided["auto_tune_paf"]["requested"])
        self.assertTrue(guided["auto_tune_paf"]["effective"])
        manual = self.inspect(["--no-auto-tune-paf","--filter-method","manual"])
        self.assertIsNone(manual["asa_method"]["effective"])
        self.assertEqual(manual["filter_method"]["effective"],"manual")
