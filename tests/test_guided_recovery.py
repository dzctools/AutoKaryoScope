"""Local recovery is opt-in and separate from trusted anchor protection."""
import json
import random
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

from synteny_plot.asa import run_asa
from synteny_plot.local_recovery import _junction_evidence, recover
from synteny_plot.paf import parse_paf_for_pair


def line(x, length=2_000_000, *, chrom="q", y=None, strand="+", level=1.0,
         tp="P", mq=60, exact=True):
    y = x if y is None else y
    fields = [chrom, 20_000_000, y, y+length, strand, "r", 20_000_000, x, x+length,
              round(level*length), length, mq, "tp:A:"+tp]
    if exact:
        fields.append(f"cg:Z:{length}M")
    return "\t".join(map(str, fields))


def fixture(**kwargs):
    return [line(0), line(3_000_000, 160_000, strand="-", **kwargs),
            line(6_000_000), line(10_000_000)]


def parse(data):
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/"x.paf"
        path.write_text("\n".join(data)+"\n")
        return parse_paf_for_pair(path, ["r"], ["q", "t", "u"], 0, "R", "Q",
                                  min_block=0, min_identity=0, retain_asa_geometry=True,
                                  upper_lengths={"r": 20_000_000},
                                  lower_lengths=dict.fromkeys("qtu", 20_000_000))


def guided(data, **options):
    args = SimpleNamespace(seed=0, **options)
    return run_asa(parse(data), args, method="synteny-guided")


class Recovery(unittest.TestCase):
    def test_indexed_boundaries_match_pairwise_comparison(self):
        rng = random.Random(17)
        for n in (1, 2, 3, 4, 7, 8, 11, 31, 50, 101):
            for _ in range(12):
                rows = [dict(alignmentId=str(i), upperStart=0, lowerStart=0,
                             upperEnd=rng.choice([1, 2, 4, 8, rng.randrange(1, 20)]),
                             lowerEnd=rng.randrange(1, 50), pafType=rng.choice(["P", "S", "I", "i", ""]),
                             identity=rng.choice([.70, .90, .95, 1]),
                             mapq=rng.choice([0, 5, 60, 255])) for i in range(n)]
                requested = {r["alignmentId"] for r in rows if rng.randrange(3)}
                conflicts, dominated = set(), set()
                _junction_evidence(rows, requested, conflicts, dominated)
                for b in rows:
                    aid = b["alignmentId"]
                    peers = [a for a in rows if a is not b and aid in requested and
                             all(2*min(a[key], b[key]) >= max(a[key], b[key])
                                 for key in ("upperEnd", "lowerEnd"))]
                    self.assertEqual(aid in conflicts, bool(peers))
                    self.assertEqual(aid in dominated, any(
                        a["pafType"] not in ("S", "i") and a["identity"] > b["identity"]
                        and a["mapq"] != 255 and (b["mapq"] == 255 or a["mapq"] > b["mapq"])
                        for a in peers))

    def test_disabled_and_opt_in(self):
        data = fixture(level=.91, mq=6)
        baseline = guided(data)
        self.assertEqual(baseline, guided(data, guided_local_recovery="off"))
        kept, params, *_ = guided(data, guided_local_recovery="combined")
        self.assertEqual(len(kept), len(baseline[0])+1)
        self.assertEqual(params["local_protection"], baseline[1]["local_protection"])
        self.assertEqual(params["search_selected_alignment_ids"], baseline[1]["search_selected_alignment_ids"])
        added = params["local_recovery"]["records"]
        self.assertEqual([(r["paf_line"], r["reason"], r["novel_paired_bp"]) for r in added],
                         [(2, "backbone_projection", 160_000)])
        self.assertEqual(params["alignment_trace"][-1]["added_alignment_ids"], [added[0]["alignment_id"]])

    def test_backbone_midpoints_only(self):
        data = fixture(level=.91, mq=6)
        baseline = guided(data)
        kept, params, *_ = guided(data, guided_local_recovery="backbone")
        self.assertEqual(len(kept), len(baseline[0])+1)
        self.assertEqual(params["local_protection"], baseline[1]["local_protection"])
        self.assertEqual([r["reason"] for r in params["local_recovery"]["records"]],
                         ["backbone_projection"])
        # No interpolation from an unsupported pair, far-away copy, or
        # a same-locus competing path, even when the partner cap is disabled.
        rows = parse([line(0), line(0, 120_000, chrom="t"),
                      line(0, 120_000, y=4_000_000), line(0, strand="-")])
        args = dict(max_partners_per_chr=0, partner_cap_mode="both")
        ids = {rows[0]["alignmentId"]}
        self.assertFalse(recover(rows, rows[:1], args, ids, "backbone")[0])
        self.assertTrue(recover(rows, rows[:1], args, ids, "combined")[0])

    def test_weak_projection_is_not_trusted(self):
        for mq in (0, 255):
            kept, params, *_ = guided(fixture(mq=mq), guided_local_recovery="combined")
            self.assertEqual(params["local_protection"]["protected_count"], 3)
            self.assertEqual(params["local_recovery"]["added"], 1)
            self.assertEqual(len(kept), 4)

    def test_reject_missing_geometry_poor_support_and_below_floor(self):
        for data, options in ((fixture(mq=6, exact=False), {}),
                              (fixture(mq=6, level=.2), {}),
                              (fixture(tp="S", mq=255), {}),
                              (fixture(mq=6), dict(asa_min_block_explicit=True, min_block=160_001))):
            kept, params, *_ = guided(data, guided_local_recovery="combined", **options)
            self.assertEqual(params["local_recovery"]["added"], 0)
            self.assertNotIn(2, [r["pafLine"] for r in kept])

    def test_controlled_projection_and_conflicting_path(self):
        for strand in "+-":
            data = [line(0), line(3_000_000, 160_000, strand=strand, level=.95, mq=25),
                    line(3_000_000, 160_000, strand="+" if strand == "-" else "-", level=.95, mq=25)]
            rows = parse(data)
            params = dict(max_partners_per_chr=1, partner_cap_mode="both")
            a, _ = recover(rows, rows[:2], params, set(), "projection")
            b, report = recover(rows, rows[:2], params, set(), "path")
            self.assertFalse(a)
            self.assertEqual(b, [rows[2]])
            self.assertEqual(report["records"][0]["novel_paired_bp"], 160_000)
            rows[1].update(identity=.99, mapq=60)
            self.assertFalse(recover(rows, rows[:2], params, set(), "path")[0])

    def test_partner_cap_and_primary_priority(self):
        rows = parse([line(0), line(0, 120_000, chrom="t", tp="S"),
                      line(0, 120_000, chrom="u", level=.94, mq=18)])
        for order in (rows, rows[::-1]):
            for cap, expected in ((1, set()), (2, {"u"}), (0, {"u", "t"})):
                params = dict(max_partners_per_chr=cap, partner_cap_mode="both")
                extra, report = recover(order, rows[:1], params, set(), "combined")
                self.assertEqual({r["lower"] for r in extra}, expected)
                self.assertEqual(report["added"]+sum(report["rejected"].values()), 2)

    def test_cli_scope_and_drawing(self):
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            for chrom in "rq":
                (root/f"{chrom}.fai").write_text(f"{chrom}\t20000000\n")
            (root/"x.paf").write_text("\n".join(fixture(mq=6))+"\n")
            cmd = [sys.executable, "-B", str(Path(__file__).resolve().parents[1]/"AutoKaryoScope.py"),
                   "r.fai", "q.fai", "--pafs", "x.paf", "--prefix", "p", "-o", ".",
                   "--guided-local-recovery", "--max-blocks", "2"]
            for flag in (["--no-auto-tune-paf"], ["--asa-method", "information-constrained"]):
                proc = subprocess.run(cmd+flag, cwd=root, text=True, capture_output=True, timeout=30)
                self.assertNotEqual(proc.returncode, 0)
                self.assertIn("--guided-local-recovery requires", proc.stderr)
            proc = subprocess.run(cmd, cwd=root, text=True, capture_output=True, timeout=30)
            self.assertEqual(proc.returncode, 0, proc.stderr)
            trace = json.loads((root/"p.asa_drawing_trace.json").read_text())["per_adjacent_pair"]["0"]
            self.assertEqual((trace["before"], trace["after"]), (4, 2))
            self.assertEqual((trace["protected_count"], trace["recovered_count"]), (3, 1))
            self.assertEqual(len(trace["recovered_not_drawn"]), 1)
