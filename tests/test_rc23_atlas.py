"""Regression cases for native coordinate identity and linked standalone views."""
import base64
import contextlib
import csv
import gzip
import io
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

from synteny_plot import (annotation_bundle, centromere_atlas, centromere_density as density,
                          centromere_position_view, flank_atlas, html_builder, plate_cli,
                          refresh_centromeres as refresh, region_companions)
from synteny_plot.centromere_moddotplot import METHOD


class AtlasRegression(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.path = Path(temp.name)

    def put(self, name, data):
        path = self.path/name
        path.write_text(data if isinstance(data, str) else json.dumps(data), encoding="utf-8")
        return path

    def test_literal_chunk_precedes_alias(self):
        literal = "r_chunk1_21_30"
        self.put("trf.bed", literal+"\t0\t5\n")
        manifest = self.put("data.json", [dict(species="A", trf="trf.bed",
                                               lengths={literal: 10, "r.fasta": 100})])
        records = density.run_manifest(manifest, self.path/"density", bin_size=5, seed_window=5)
        self.assertEqual([r["totalUnionBp"] for r in records], [5, 0])
        self.assertEqual(records[0]["candidate"]["start"], 0)
        self.assertIsNone(records[1]["candidate"])

    def test_unique_and_ambiguous_aliases(self):
        feature = dict(chr="r_chunk1_21_30", start=0, end=10)
        for seq in ("r", "r.fasta"):
            mapped = density._resolve_repeat(feature, {seq: 30})
            self.assertEqual((mapped["chr"], mapped["start"], mapped["end"]), (seq, 20, 30))
            self.assertEqual(mapped["input_chr"], feature["chr"])
        self.assertIsNone(density._resolve_repeat(feature, {"q": 30}))
        for lengths in ({"r.fasta": 29}, {"r": 30, "r.fasta": 30},
                        {"r": 30, feature["chr"]: 9}, {"r": 30, feature["chr"]+".fasta": 10},
                        {"r.fasta": 30, "r.fasta_chunk1_21_30": 10}):
            with self.subTest(lengths=lengths), self.assertRaises(ValueError):
                density._resolve_repeat(feature, lengths)

    @unittest.skipUnless(shutil.which("node"), "Node required to execute the position viewer")
    def test_position_matches_selected_reference(self):
        script = centromere_position_view.SCRIPT.split("function drawPositionAudit")[0]
        refs = density.compare_intervals(dict(start=0, end=10), [dict(start=i, end=i+10) for i in (0,20)])
        script += "const refs="+json.dumps(refs)+";"+"""
const c={id:'b',start:20,end:30}, choose=rows=>positionComparison({comparison:rows},c);
const correct=choose(refs), dup=choose([...refs,refs[1]]), absent=choose([refs[0]]);
refs[0].referenceId='b';
console.log(JSON.stringify([correct.overlapBp,dup,absent,choose(refs)]));
"""
        result = subprocess.check_output(["node", "-"], input=script, text=True)
        self.assertEqual(json.loads(result), [0, None, None, None])

    @staticmethod
    def matrix():
        return dict(id="m1", upperId="cen:2", lowerId="cen:2", upperWindow=[0,10],
                    lowerWindow=[0,10], binSize=10, shape=[1,1], method=METHOD,
                    status="complete", selfHalf="upper", measureKind="estimatedIdentity",
                    cells=[dict(i=0, j=0, estimatedIdentity=1.0)],
                    parameters=dict(identityUnits="fraction"),
                    source=dict(upperChrom="r",lowerChrom="r",upperSpecies="A",lowerSpecies="A"))

    def test_missing_and_empty_shards_rejected_before_publication(self):
        candidate = dict(id="cen:2", species="A", chr="r", start=0, end=10,
                         window=dict(start=0,end=10), detailFile="c.js")
        m = self.matrix()
        m.pop("cells")
        m["dataFile"] = "m.js"
        bundle = self.path/"bundle"
        bundle.mkdir()
        (bundle/"centromere_details.json").write_text(json.dumps(dict(
            schemaVersion=1, comparisons=[], matrices=[m], candidates=[candidate])))
        for path in (None, "c.js", "m.js"):
            if path:
                (bundle/path).write_text("stub" if path == "c.js" else "")
            with self.assertRaisesRegex(ValueError,"Missing or empty"):
                centromere_atlas.refresh_atlas(bundle, self.path/"result")
            self.assertFalse((self.path/"result").exists())

    def test_flank_candidates_and_status(self):
        inv = self.put("inventory", "species\taccession\tlength\trole\tmolecule\tchromosome\n"+
                       "".join(f"{s}\tr\t100\tassembled-molecule\tChromosome\t1\n" for s in "AB"))
        ws = [dict(species=s,chrom="r",candidate=[i,i+10],start=i-5,end=i+15)
              for i in (10,60) for s in "AB"]
        reports, runs = [], []
        for w,status in zip(ws[::2],["window_exceeds_run_limit","low_complexity_or_ambiguous_flank"]):
            a=dict(chr="r",src=[0,10],dst=[0,10],bp=10,line=1,strand="+")
            rec=dict(species="A",chrom="r",candidate=w["candidate"],partnerSpecies="B",flank=14000,
                     projectedCore=w["candidate"],left=a,right=a,status="anchored",
                     leftStatus="accepted",rightStatus="accepted",paf="original")
            reports.append(rec)
            runs.append(dict(status=status,windows=ws[:2],id=status,evidence=[rec],ribbons=[],orientation="+"))
        flank_atlas.publish(inv,ws,reports,dict(aligner="test",results=runs),[],self.path)
        with (self.path/"comparisons.tsv").open() as f:
            rows=list(csv.DictReader(f,delimiter="\t"))
        self.assertEqual([r["realignment_status"] for r in rows], [r["status"] for r in runs])
        self.assertEqual([r["overlap_bp"] for r in rows], ["10","10"])
        data,_=annotation_bundle._slot((self.path/"index.html").read_text(),annotation_bundle.CATALOG_SLOT)
        self.assertEqual(data["stats"]["windows"],4)
        self.assertIn("14 kb",data["title"])
        self.assertIsNone(flank_atlas._partner([(1,11),(3,13)], (2,12)))

    def test_refresh_matrices_and_sidecar(self):
        src = self.path/"source.html"
        genomes = [dict(label="A",records=[dict(seq_id="r",length=100)])]
        layer = dict(regions=[dict(id="cen:2", species="A", row=0, chr="r", start=0, end=10)])
        m = self.matrix()
        payload = gzip.compress(json.dumps({"cells": m.pop("cells")}).encode())
        packed = dict(encoding="gzip-base64",payload=base64.b64encode(payload).decode())
        m["dataFile"]="m.js"
        self.put("m.js",'window.AutoKySMatrixData=window.AutoKySMatrixData||{};\n'+
                 'window.AutoKySMatrixData["m1"]='+json.dumps(packed)+';\n')
        region_companions.write_companions(src,layer,genomes,[],[[]],[m])
        src.write_text(html_builder.build_html(genomes,[],[[]],"test",1000,600,100,50,
                       [80],20,.1,.1,.2,1,3,centromeres=layer))
        bed = self.put("f.bed","#type=gene species=A\nr\t0\t1\n")
        dest = self.path/"new"/"moved.html"
        with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
            refresh.main(["--html",str(src),"--feature-bed",str(bed),"-o",str(dest)])
            next_layer = refresh.load_plot(dest)["CONFIG"]["centromeres"]
            for k in ("detailPage","complexPage"):
                self.assertTrue((dest.parent/next_layer[k]).is_file())
            self.assertEqual(next_layer["matrixRefresh"]["reused"], ["m1"])
            self.assertIn('"estimatedIdentity":1.0', (dest.parent/next_layer["detailPage"]).read_text())
            new = self.put("new.tsv","species\tsequence_id\tstart_native\tend_native\nA\tr\t1\t10\n")
            changed = dest.parent/"changed.html"
            refresh.main(["--html",str(src),"--centromeres",str(new),"-o",str(changed)])
            log = refresh.load_plot(changed)["CONFIG"]["centromeres"]["matrixRefresh"]
            self.assertEqual(log["reused"], [])
            self.assertIn("changed coordinates", log["excluded"][0]["reason"])
            self.put("m.js","invalid")
            other = dest.parent/"bad.html"
            refresh.main(["--html",str(src),"--feature-bed",str(bed),"-o",str(other)])
            log = refresh.load_plot(other)["CONFIG"]["centromeres"]["matrixRefresh"]
            self.assertEqual(log["reused"], [])
            self.assertIn("sidecar", log["excluded"][0]["reason"])

    def test_plate_assembly_not_local_identifier(self):
        self.put("x.paf","q\t10\t0\t10\t+\tr\t10\t0\t10\t10\t10\t60\tcg:Z:10=\n")
        for fixed in (True,False):
            names=[]
            for i in range(3):
                rows=[dict(id=c if fixed else c+str(i),species=c+str(i) if fixed else c,
                           label=c,chrom=c,start=0,end=10) for c in ("r","q")]
                names.append(str(self.put(str(i)+".json",dict(title="x",rows=rows,pairs=[
                    dict(upper=rows[0]["id"],lower=rows[1]["id"],paf="x.paf",space="genome")]))))
            output=self.path/str(fixed)
            args=["--manifests",*names,"-o",str(output)]
            with contextlib.redirect_stdout(io.StringIO()), contextlib.redirect_stderr(io.StringIO()):
                if fixed:
                    plate_cli.main(args)
                else:
                    with self.assertRaises(SystemExit):
                        plate_cli.main(args)
            self.assertEqual(output.exists(),fixed)


if __name__ == "__main__":
    unittest.main()
