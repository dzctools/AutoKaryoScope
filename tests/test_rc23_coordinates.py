"""Native-input and coordinate regression cases for the rc23 candidate."""
from copy import deepcopy
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest
from types import SimpleNamespace

from synteny_plot import (assembly_callers, centromere_details, centromere_moddotplot,
                          centromere_profiles, complex_atlas, complex_regions,
                          external_sv, flank_anchors, paf, region_align, region_cli,
                          region_companions, sv_import)


def row(*items):
    return "\t".join(map(str, items)) + "\n"


def matrix(x=0, y=0):
    return dict(id=f"{x}_{y}", upperId=str(x), lowerId=str(y),
                upperWindow=[10, 35], lowerWindow=[10, 35],
                method=centromere_moddotplot.METHOD, shape=[3, 3], binSize=10,
                status="complete", selfHalf="upper" if x == y else None,
                measureKind="estimatedIdentity", cells=[dict(i=0, j=1, estimatedIdentity=.91)],
                source=dict(upperChrom="rq"[x], lowerChrom="rq"[y],
                            upperSpecies="AB"[x], lowerSpecies="AB"[y]))


HEADER = row("#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO")


class Coordinates(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.base = Path(temp.name)
        self.genomes = [dict(label=s, records=[dict(seq_id=c, length=100)]) for s,c in zip("AB", "rq")]
        self.regions = [dict(id=str(i), row=i, species=s, chr=c, start=15, end=25)
                        for i,(s,c) in enumerate(zip("AB", "rq"))]
        self.pa = self.put("test.paf", row("q",100,0,100,"+","r",100,0,100,100,100,60,"cg:Z:100="))
        self.manifest = dict(title="demo", rows=[dict(id=s,label=s,chrom=c,start=0,end=100)
                                                 for s,c in zip("AB", "rq")],
                             pairs=[dict(upper="A",lower="B",paf="test.paf",space="genome")])

    def put(self, name, data):
        path = self.base / name
        path.write_text(data if isinstance(data, str) else json.dumps(data))
        return path

    def load(self, text, fmt="auto"):
        return sv_import.load_files([self.put("calls", text)], ["A","B"],
                                    [g["records"] for g in self.genomes], fmt)

    def test_c02_native_bounds_provenance_and_bins(self):
        def split(*matrices):
            return centromere_moddotplot.split_imported_matrices(list(matrices), self.regions,
                                                                  genomes=self.genomes)
        kept, missing = split(matrix(), matrix(1,1), matrix(0,1))
        self.assertEqual((len(kept), missing), (3, []))
        for change in [dict(shape=[1,1]),dict(selfHalf="lower"),
                       dict(missingBins=dict(upper=[0], lower=[0])),
                       dict(missingBins=dict(upper=[3], lower=[3])),
                       dict(cells=[dict(i=0,j=3,estimatedIdentity=.9)]),
                       dict(cells=matrix()["cells"]*2),
                       dict(upperWindow=[80,105],lowerWindow=[80,105]),
                       dict(upperWindow=[10,110],lowerWindow=[10,110],shape=[10,10])]:
            with self.subTest(change=change), self.assertRaises(ValueError):
                split(dict(matrix(), **change))
        for key,value in (("upperChrom","q"), ("lowerSpecies","A")):
            bad = matrix(0,1)
            bad["source"][key] = value
            with self.assertRaises(ValueError):
                split(bad)
        with self.assertRaises(ValueError):
            split(dict(matrix(0,1), selfHalf="upper"))
        with self.assertRaises(ValueError):
            region_companions.write_companions(self.base/"a.html",dict(regions=self.regions),
                self.genomes,[],[[],[]],[dict(matrix(),shape=[1,1])])
        self.assertFalse((self.base/"a.centromere.html").exists())

    def test_c02_ambiguous_species(self):
        self.genomes[1]["records"][0]["seq_id"] = "r"
        m = matrix()
        del m["source"]["upperSpecies"]
        with self.assertRaisesRegex(ValueError, "Ambiguous"):
            centromere_moddotplot.split_imported_matrices([m], self.regions, genomes=self.genomes)

    def test_c03_flank_validation_and_orientation(self):
        windows = [dict(species="A", chrom="r", candidate=[30000,40000])]
        def scan(strand="+", n=70000, hits=70000, cg="70000="):
            self.put("test.paf",row("q",n,0,70000,strand,"r",70000,0,70000,hits,70000,60,"cg:Z:"+cg))
            return flank_anchors.scan(windows, ["A","B"], [self.pa])[0]
        for args in [dict(strand="?"),dict(n=60000),dict(hits=140000),dict(cg="1=69999X")]:
            with self.subTest(args=args), self.assertRaisesRegex(ValueError, "test.paf:1"):
                scan(**args)
        for sign in "+-":
            answer = scan(sign)
            self.assertEqual((answer["status"], answer["projectedCore"]), ("anchored",[30000,40000]))
            self.assertEqual(answer["left"]["dst"], (0,30000) if sign=="+" else (40000,70000))

    @unittest.skipUnless(shutil.which("samtools"), "samtools not installed")
    def test_c04_fresh_index_does_not_touch_sibling(self):
        src = self.put("two.fa", ">r\nAAAAAAAAAA\n>s\nGGGGGGGGGG\n")
        subprocess.run(["samtools", "faidx", src], check=True)
        index = self.base/"two.fa.fai"
        saved = index.read_bytes(), index.stat().st_mtime_ns
        self.put("two.fa", ">s\nGGGGGGGGGG\n>r\nAAAAAAAAAA\n")
        r = dict(id="R", species="A", chr="r", start=1, end=6)
        result = list(centromere_profiles.iter_native_sequences([r], {"A":src}))
        self.assertEqual(result[0][2], b"AAAAA")
        self.assertEqual(region_align._window(dict(r,chrom="r",fasta="two.fa"),self.base,"samtools"), b"AAAAA")
        self.assertEqual(saved, (index.read_bytes(),index.stat().st_mtime_ns))

    def test_c05_region_syRI_inventory_and_absent_cigar(self):
        path = self.put("reg.json", self.manifest)
        for matches, width, cg in ((15,15,"10="),(10,10,"1=9X"),(10,10,""),(10,10,"10=bad")):
            self.put("test.paf", row("q",100,0,10,"+","r",100,0,10,matches,width,60,"cg:Z:"+cg))
            for check, input_path in ((complex_regions.build_region_data,path),(external_sv.validate_syri_paf,self.pa)):
                with self.subTest(check=check.__name__,cg=cg), self.assertRaisesRegex(ValueError,"test.paf:1"):
                    check(input_path)
        self.put("test.paf", row("q",100,0,10,"-","r",100,0,10,9,9,255,"cg:Z:10=","nn:i:1"))
        self.assertEqual(external_sv.validate_syri_paf(self.pa)["records"],1)
        self.assertEqual(complex_regions.build_region_data(path)["links"][0]["paired_bp"],10)
        self.put("test.paf",row("q",200,0,10,"+","r",100,0,10,9,10,60))
        self.assertEqual(complex_regions.build_region_data(path)["stats"]["paf_no_cg"],1)
        blocks = paf.parse_paf_for_pair(self.pa,{"r":100},{"q":200},0,"A","B",min_block=1,retain_asa_geometry=True)
        self.assertEqual(blocks[0]["asaGeometry"],"endpoint_proxy_missing_cigar")
        inventory = self.put("inv",row("species","accession","length","role","molecule","chromosome")+
            "".join(row(s,c,100,"assembled-molecule","Chromosome",1) for s,c in zip("AB","rq")))
        with self.assertRaisesRegex(ValueError,"test.paf:1: .*inventory"):
            complex_atlas.assemble(inventory,[],[],[path],self.base)

    def test_c06_blank_bed_column(self):
        for text in ("r\t\t20\t30\n","r\t10\t\t30\n"):
            with self.assertRaisesRegex(ValueError,"x.bed:1"):
                centromere_details.add_sources({},self.genomes,[("bed:tool","A",self.put("x.bed",text))])
        for text in ("r\t10\t20\t30\n","r 10 20 30\n"):
            cfg = {}
            centromere_details.add_sources(cfg,self.genomes,[("bed:tool","A",self.put("x.bed",text))])
            hit = cfg["centromeres"]["regions"][0]
            self.assertEqual((hit["start"],hit["end"]),(10,20))

    def test_c07_explicit_source_signatures(self):
        inv = HEADER + row("r",10,"v","A","<INV>",".","PASS","SVTYPE=INV;END=20")
        for source,name,start in [("SVIM-asm-v1.0.3","svim-asm",9),("SVIM-asm 1.0.3","svim-asm",9),
                                  ("synthetic-merge-not-SVIM-asm","vcf",10),("not-MUMandCo","vcf",10)]:
            event, = self.load("##source="+source+"\n"+inv)["events"]
            self.assertEqual((event["caller"],event["ref"]["start"]),(name,start))
        conflicting = "##source=MUMandCo\n##source=SVIM-asm-v1.0.3\n"+inv
        with self.assertRaisesRegex(ValueError,"ambiguous"):
            self.load(conflicting)
        self.assertEqual(self.load(conflicting,"vcf")["events"][0]["ref"]["start"],10)

    def test_c08_original_bounds_and_indel_padding(self):
        def allele(pos):
            return HEADER+row("r",pos,"d","ACCTA","AA",".","PASS",".")
        with self.assertRaisesRegex(ValueError,"REF"):
            self.load(allele(97))
        hit, = self.load(allele(96))["events"]
        self.assertEqual((hit["ref"]["start"],hit["ref"]["end"]),(96,99))
        for text in (row("r",1,50,"-","-","q",20,20,"i","SYN1","INS"),
                     row("r",10,10,"-","-","q",20,20,"d","SYN1","DEL"),
                     row("r",10,10,"-","-","q",101,95,"i","INV1","INS")):
            with self.assertRaisesRegex(ValueError,"calls:1"):
                self.load(text)
        hit, = self.load(row("r",10,10,"-","-","q",24,20,"i","INV1","INS"))["events"]
        self.assertEqual((hit["qry"]["start"],hit["qry"]["end"]),(19,23))
        src, = self.load(row("r",1,10,"-","-","q",1,10,"SYN1","-","SYN"))["sources"]
        self.assertEqual((src["skipped_non_event_rows"],src["count"]),(1,0))

    def test_c09_overlapping_windows_do_not_generate_duplicate_fragments(self):
        candidates = [dict(id=str(i),species=s,chr=c,window=dict(start=a,end=b),start=a,end=b)
                      for i,(s,c,a,b) in enumerate([("A","r",0,80),("A","r",20,60),("B","q",0,80),
                                                    ("A","r",0,80)])]
        self.put("test.paf",self.pa.read_text()*2)
        blocks = paf.parse_paf_for_pair(self.pa,{"r":100},{"q":100},0,"A","B",min_block=1)
        catalog = region_companions.build_catalog(self.genomes, blocks, [[],[]], candidates)
        comparisons = centromere_details.make_comparisons(candidates,catalog)
        self.assertEqual(len(comparisons),3)
        for comparison in comparisons:
            self.assertEqual([link["source_line"] for link in comparison["links"]],[1,2])

    def test_c10_gt_scope_and_counts(self):
        args = SimpleNamespace(threads=1, external_sv_min_size=1, sv_alignment_preset="asm5")
        exes = {name:"unused" for name in assembly_callers.REQUIREMENTS["paftools"]}
        def fake(cmd, folder, manifest, **kw):
            if kw.get("stdout") == "align.paf":
                (folder/"align.paf").write_text(self.pa.read_text())
            if kw.get("stdout") == "calls.vcf":
                (folder/"calls.vcf").write_text(HEADER.rstrip()+"\tFORMAT\tS\n"+
                    row("r",10,"v","A","AT,AGGG",".","PASS",".","GT","0/1"))
        audit = {}
        results = list(assembly_callers.run_pair("paftools",self.pa,self.pa,"asm5",args,exes,self.base,audit,fake))
        self.assertEqual(len(results),2)
        self.assertIn("no per-ALT", audit["genotype_filter_scope"])

    def test_e06_undrawn_source_is_local(self):
        for i, (text,status,count) in enumerate([("", "empty",0),(self.pa.read_text().replace("q","q2"),"not_drawn",1),
                                                  (None,"skipped",None)]):
            data=deepcopy(self.manifest)
            if text is None:
                data["pairs"]=[dict(upper="A",lower="B",skip=True)]
            else:
                self.put("test.paf",text)
            dest=self.base/f"page{i}.html"
            region_cli.export_region(self.put("local.json",data),dest)
            item,=json.loads(dest.with_suffix(".audit.json").read_text())["inputs"]
            self.assertEqual((item["status"],item["records"]),(status,count))
            if text is not None:
                self.assertEqual(item["sha256"],hashlib.sha256(text.encode()).hexdigest())
                self.assertNotIn(item["sha256"],dest.read_text())
                self.assertNotIn("test.paf",dest.read_text())

    def test_f06_unknown_outside_and_paired(self):
        for chrom,start,status in [("other",10,"unknown_sequence"),("r",40,"outside_windows"),("r",10,"loaded")]:
            candidate = dict(id="c",species="A",chr="r",start=10,end=15,window=dict(start=10,end=15),
                             sources=[],repeats=[],notes=[])
            ann = self.put("rep.bed",row(chrom,start,start+2))
            audit, = centromere_details.add_repeats([candidate],{"A":{"r":100}},None,[("A","TRF",ann)])
            self.assertEqual(audit["status"],status)
            self.assertEqual(audit["assignedRecords"]+audit["outsideWindowRecords"]+audit["unknownSequenceRecords"],1)
            self.assertEqual(audit["windowAssignments"],int(status=="loaded"))
