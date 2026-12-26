"""Independent checks for guided admission, local evidence and drawing scope."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

from synteny_plot.asa import (METHODS, SYNTENY_GUIDED, RETENTION_METHODS,
                              _guided_equivalents, run_asa)
from synteny_plot.filters import apply_drawing_caps, filter_non_dominant_noise_by_dominant_pairs
from synteny_plot.paf import parse_paf_for_pair


def paf(lo, n=1_000_000, *, chrom="C", strand="+", tp="P", mq=60, cigar="default", matches=None):
    fields = [chrom, 20_000_000, lo, lo+n, strand, "A", 20_000_000, lo, lo+n,
              n if matches is None else matches, n, mq, "tp:A:"+tp]
    if cigar:
        fields.append("cg:Z:" + (f"{n}=" if cigar == "default" else cigar))
    return "\t".join(map(str, fields))


def settings(**overrides):
    return SimpleNamespace(**dict(dict(seed=0, block=False, block_limit=2, auto_tune_paf=True,
                                       max_blocks=0, cap_to_target_blocks=False, target_blocks=0,
                                       target_blocks_per_pair=0), **overrides))


def blocks(lines):
    with TemporaryDirectory() as tmp:
        p = Path(tmp) / "test.paf"
        p.write_text("\n".join(lines)+"\n")
        return parse_paf_for_pair(p, {"A":20_000_000}, {n:20_000_000 for n in "CDEFG"},
                                  0, "a", "b", min_block=0, min_identity=0, retain_asa_geometry=True)


def special(**params):
    return [paf(0,3_000_000), paf(4_000_000,200_000,strand="-",**params),
            paf(8_000_000,3_000_000), paf(12_000_000,3_000_000)]


def guided(lines, **opts):
    return run_asa(blocks(lines), settings(**opts), method=SYNTENY_GUIDED)


class GuidedEvidence(unittest.TestCase):
    def test_duplicate_votes_do_not_change_partner_cap(self):
        rows = [paf(i*1_000_000,chrom=k) for i,k in enumerate("CDEFG")]
        for data in [rows, rows + [rows[-1]], rows[::-1] + [rows[-1]]]:
            kept, p, *_ = guided(data)
            self.assertEqual(sorted(b["lower"] for b in kept),list("CDEF"))
            self.assertEqual(p["canonical_blocks"],5)
            self.assertEqual(p["local_protection"]["excluded_partner_count"],1)
            self.assertEqual(p["local_protection"]["protected_count"],4)

    def test_short_partner_votes_before_partner_cap(self):
        rows = special(chrom="D")
        kept, p, *_ = guided(rows)
        self.assertIn("D", {b["lower"] for b in kept})
        self.assertEqual(p["local_protection"]["candidate_count"],4)
        kept, p, *_ = guided(rows, max_partners_per_chr=1)
        self.assertNotIn("D", {b["lower"] for b in kept})
        self.assertEqual(p["local_protection"]["excluded_partner_count"],1)

    def test_distinguish_orientation_locus_and_gapped_geometry(self):
        # Two different exact paths share endpoints, length and quality.
        row = paf(0,10,matches=9)
        def gapped(cg):
            parts = row.split("\t")
            parts[10] = "11"
            parts[-1] = "cg:Z:"+cg
            return "\t".join(parts)
        data = [row, row, paf(0,10,strand="-"), paf(0,10,chrom="D"),
                gapped("2=1I2=1D5="),gapped("3=1I1=1D5=")]
        self.assertEqual(len(_guided_equivalents(blocks(data))),5)

    def test_primary_and_secondary_order_both_directions(self):
        for cigar in ("200000M","200000=",None):
            for strand in ("+","-"):
                primary = paf(4_000_000,200_000,strand=strand,cigar=cigar)
                secondary = primary.replace("tp:A:P","tp:A:S")
                lines = special()
                lines[1:2] = [primary,secondary]
                for rows in (lines, lines[::-1]):
                    kept,p,*_ = guided(rows)
                    self.assertEqual(p["canonical_blocks"],4)
                    self.assertEqual(p["local_protection"]["protected_count"],4 if cigar else 3)
                    elected = p["alignment_trace"][1]["kept_alignment_ids"]
                    self.assertIn(blocks(rows)[rows.index(primary)]["alignmentId"],elected)
                    if cigar:
                        self.assertEqual(len(kept),4)
                        self.assertEqual({b["pafType"] for b in kept},{"P"})

    def test_untrusted_rows_cannot_claim_local_protection(self):
        for variant in [dict(mq=255),dict(mq=19),dict(tp="S"),dict(tp="i"),
                        dict(matches=180000),dict(cigar="1M"),dict(cigar=None)]:
            _,p,*_ = guided(special(**variant))
            self.assertEqual(p["local_protection"]["candidate_count"],3,variant)

    def test_exclusive_endpoint_required_for_protection(self):
        data = special()+[paf(4_000_000,200_000,strand="+")]
        _,p,*_ = guided(data)
        self.assertEqual(p["local_protection"]["candidate_count"],3)

    def test_admission_cannot_be_reversed_by_rescue_or_fallback(self):
        data = blocks(special())
        for method in METHODS:
            for floor in (200001, 3000001):
                opts = settings(asa_min_block_explicit=True,min_block=floor)
                kept,p,*_ = run_asa(data,opts,method=method)
                self.assertEqual(p["admission"]["min_block"],floor)
                self.assertTrue(all(b["alnLen"] >= floor for b in kept))
                self.assertEqual(p["admission"]["admitted_blocks"],3 if floor==200001 else 0)

    def test_manual_filters_do_not_leak_into_search(self):
        a = guided(special())
        b = guided(special(),min_block=4_000_000,min_pair_aln=90_000_000,
                   min_pair_blocks=100,min_identity=1,min_mapq=254,max_bottom_per_top=1)
        self.assertEqual(a,b)

    def test_all_drawing_controls_independent_of_search(self):
        variants = [(dict(block=True),2),(dict(max_blocks=2),2),(dict(block_limit=2),4),
                    (dict(cap_to_target_blocks=True,target_blocks=1),1),
                    (dict(cap_to_target_blocks=True,target_blocks_per_pair=2),2),
                    (dict(cap_to_target_blocks=True),4),(dict(target_blocks=1),4)]
        for method in (SYNTENY_GUIDED,*RETENTION_METHODS):
            raw = blocks(special())
            original = run_asa(raw,settings(),method=method)
            for changes, expected in variants:
                args = settings(**changes)
                result = run_asa(raw,args,method=method)
                self.assertEqual(result[0],original[0])
                self.assertEqual(result[3:],original[3:])
                self.assertEqual(result[1]["alignment_trace"],original[1]["alignment_trace"])
                self.assertEqual(len(apply_drawing_caps(result[0],args,2)),expected)

    def test_final_noise_exempts_only_local_ids(self):
        raw = blocks(special(chrom="D"))
        key = raw[1]["alignmentId"]
        kept,report,_ = filter_non_dominant_noise_by_dominant_pairs(
            raw,dominant_chr_pair_keys=[(0,"A","C")],protected_ids={key})
        self.assertEqual(kept,raw)
        self.assertIn("local_protection",next(r["reason"] for r in report if r["lower"]=="D"))


class GuidedCLI(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.path = Path(temp.name)
        self.script = Path(__file__).resolve().parents[1]/"AutoKaryoScope.py"
        (self.path/"a.fai").write_text("A\t20000000\n")
        (self.path/"b.fai").write_text("C\t20000000\nD\t20000000\n")
        self.paf = self.path/"test.paf"
        self.paf.write_text("\n".join(special())+"\n")

    def invoke(self,*args):
        r = subprocess.run([sys.executable, str(self.script),*args],cwd=self.path,text=True,capture_output=True)
        self.assertEqual(r.returncode,0,r.stderr)
        return r

    def calculation(self,name,*args):
        self.invoke("a.fai","b.fai","--pafs","test.paf","--prefix",name,"-o",".",
                    "--asa-method","synteny-guided",*args)
        def get(kind):
            return json.loads((self.path/f"{name}.{kind}.json").read_text())
        return get("effective_config"),get("asa_drawing_trace"),get("pair0.existing_paf.asa_trace")

    def test_config_declares_explicit_floor_and_ignored_options(self):
        (self.path/"config.json").write_text(json.dumps({"parameters":{"min_block":200001,"min_pair_blocks":4}}))
        r = self.invoke("--config","config.json","--explain-config")
        self.assertIn("explicit_admission_floor",r.stdout)
        self.assertIn("higher threshold",r.stdout)
        self.assertIn("--min-pair-blocks",r.stderr)
        config,draw,trace = self.calculation("floor","--config","config.json")
        self.assertEqual(config["parameters"]["min_block"]["admission_floor"],200001)
        self.assertEqual(trace["parameters"]["admission"]["admitted_blocks"],3)
        self.assertEqual(draw["minimum_input_retention"],1.0)
        self.assertEqual(draw["after"],3)
        config,draw,trace = self.calculation("override","--config","config.json","--min-block","1")
        self.assertEqual(config["parameters"]["min_block"]["admission_floor"],1)
        self.assertEqual(draw["after"],4)

    def test_display_limits_leave_selected_ids_and_preset_unchanged(self):
        c,d,t = self.calculation("full")
        self.assertEqual(d["before"],4)
        self.assertEqual(d["after"],4)
        for index,opts in enumerate([["--block","--block-limit","2"],["--max-blocks","2"],
                                      ["--cap-to-target-blocks","--target-blocks-per-pair","2"]]):
            cc,dd,tt = self.calculation(f"cap{index}",*opts)
            self.assertEqual(c["data_derived"]["selected_presets"],cc["data_derived"]["selected_presets"])
            self.assertEqual(tt["final_alignment_ids"],t["final_alignment_ids"])
            self.assertEqual((dd["before"],dd["after"]),(4,2))
            self.assertEqual(len(dd["per_adjacent_pair"]["0"]["protected_not_drawn"]),2)

    def test_explicit_weak_cleanup_counted_separately(self):
        self.paf.write_text("\n".join(special(chrom="D"))+"\n")
        _,draw,_ = self.calculation("weak","--clean-weak-pairs","--min-weak-pair-blocks","2")
        p = draw["per_adjacent_pair"]["0"]
        self.assertEqual(p["excluded_cleanup_count"],1)
        self.assertEqual(p["protected_not_drawn"],[])

    def test_proxy_geometry_is_reported_and_not_protected(self):
        data = special(cigar=None)
        data[0] = paf(0,3_000_000,cigar="100=")
        self.paf.write_text("\n".join(data)+"\n")
        r = self.invoke("a.fai","b.fai","--pafs","test.paf","--prefix","x","-o",".",
                        "--asa-method","synteny-guided")
        self.assertIn("missing_cg=1 invalid_cg=1",r.stderr)
        self.assertIn("minimap2 -c --eqx",r.stderr)
        t = json.loads((self.path/"x.pair0.existing_paf.asa_trace.json").read_text())
        self.assertEqual(t["geometry"]["endpoint_proxy"],2)
        self.assertEqual(t["parameters"]["local_protection"]["candidate_count"],2)

    def test_global_cap_can_hide_an_entire_adjacent_pair(self):
        (self.path/"c.fai").write_text("E\t20000000\n")
        (self.path/"second.paf").write_text(paf(0,4_000_000,chrom="E").replace("\tA\t","\tC\t")+"\n")
        r = self.invoke("a.fai","b.fai","c.fai","--pafs","test.paf,second.paf","--prefix","x",
                        "-o",".","--asa-method","synteny-guided","--max-blocks","1","--pair-workers","1")
        self.assertIn("adjacent pair indices [0]",r.stderr)
        trace = json.loads((self.path/"x.asa_drawing_trace.json").read_text())
        self.assertEqual(trace["adjacent_pairs_hidden_by_cap"],[0])
        self.assertEqual(trace["per_adjacent_pair"]["0"]["after"],0)


class ProtectionEvidence(unittest.TestCase):
    methods = (SYNTENY_GUIDED,*RETENTION_METHODS)

    def test_equivalent_high_score_untrusted_row_cannot_hide_trusted_record(self):
        for kind in ("P","I",None):
            trusted = paf(4_000_000,200_000,strand="-",mq=20,matches=198000,tp=kind or "P",cigar="200000M")
            if kind is None:
                trusted = trusted.replace("\ttp:A:P","")
            for tag,mq in (("S",60),("i",60),("P",255)):
                other = paf(4_000_000,200_000,strand="-",tp=tag,mq=mq,cigar="200000M")
                data = special()
                data[1:2] = [trusted,other]
                for order in (data,data[::-1]):
                    raw = blocks(order)
                    for method in self.methods:
                        kept,p,*_ = run_asa(raw,settings(),method=method)
                        local, = [b for b in kept if b["strand"]=="-"]
                        self.assertEqual(local,raw[order.index(trusted)])
                        self.assertIn(local["alignmentId"],p["local_protection"]["protected_alignment_ids"])
                        stage, = [x for x in p["alignment_trace"] if x["stage"]=="local_evidence_representatives"]
                        self.assertEqual(stage["replaced_by"],{raw[order.index(other)]["alignmentId"]:local["alignmentId"]})

    def test_no_credit_transfer_to_weak_proxy_or_competing_alignments(self):
        secondary = paf(4_000_000,200_000,strand="-",tp="S")
        for opts in (dict(mq=19),dict(mq=255),dict(cigar=None),dict(matches=180000)):
            raw = blocks(special(**opts)+[secondary])
            for method in self.methods:
                _,p,*_ = run_asa(raw,settings(),method=method)
                self.assertEqual(p["local_protection"]["protected_count"],3)
        contested = special(mq=20)+[secondary,paf(4_000_000,200_000)]
        for method in self.methods:
            _,p,*_ = run_asa(blocks(contested),settings(),method=method)
            self.assertEqual(p["local_protection"]["protected_count"],3)
            resolved, = [x for x in p["alignment_trace"] if x["stage"]=="local_evidence_representatives"]
            self.assertEqual(resolved["replaced_by"],{})

    def test_best_actual_eligible_row_and_no_bypass_of_admission(self):
        rows = special(mq=20)+[paf(4_000_000,200_000,strand="-",tp="S"),
                               paf(4_000_000,200_000,strand="-",mq=30)]
        for method in self.methods:
            for order in (rows,rows[::-1]):
                data = blocks(order)
                kept,*_ = run_asa(data,settings(),method=method)
                self.assertEqual([b["mapq"] for b in kept if b["strand"]=="-"],[30])
                kept,p,*_ = run_asa(data,settings(asa_min_block_explicit=True,min_block=200001),method=method)
                self.assertFalse(any(b["strand"]=="-" for b in kept))
                self.assertEqual(p["local_protection"]["protected_count"],3)

    def test_zero_partner_limit_remains_disabled_during_weak_cleanup(self):
        from synteny_plot.filters import filter_blocks_by_dominant_chr_pairs_with_report as clean
        data = blocks([paf(0),paf(2_000_000),paf(3_000_000,chrom="D")])
        for minimum,n in ((1,3),(2,2)):
            kept,_,_ = clean(data,max_partners_per_chr=0,min_pair_blocks=minimum)
            self.assertEqual(len(kept),n)
