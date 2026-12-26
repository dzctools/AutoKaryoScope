"""Record IDs beginning with '#' across assembly and regional inputs."""
import gzip
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from synteny_plot.complex_regions import build_region_data
from synteny_plot.external_sv import validate_syri_paf
from synteny_plot.fasta import read_fasta_records
from synteny_plot.flank_anchors import checked_alignments, scan
from synteny_plot.paf import iter_paf_records, parse_paf_for_pair


def alignment(a, b, n=10000):
    return f"{b}\t{n}\t0\t{n}\t+\t{a}\t{n}\t0\t{n}\t{n}\t{n}\t60\tcg:Z:{n}=\n"


class HashIDs(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)

    def put(self, name, text):
        path = self.root / name
        data = text.encode()
        path.write_bytes(gzip.compress(data) if name.lower().endswith(".gz") else data)
        return path

    def manifest(self, paf, a="A", b="#B", **extra):
        rows = [dict(id=k, label=k, chrom=c, start=s, end=e)
                for k, c, s, e in (("u", a, 100, 9000), ("l", b, 50, 8500))]
        pair = dict(upper="u", lower="l", paf=paf.name, space="genome")
        return self.put("m.json", json.dumps(dict(title="test", rows=rows, pairs=[pair], **extra)))

    def test_lengths(self):
        ids = ["#B", "standard", "mid#dle", "#", "##id", "#chrom"]
        expected = [dict(seq_id=c, length=4, order=i) for i,c in enumerate(ids)]
        fa = "".join(f">{c} description\nACGT\n" for c in ids)
        self.assertEqual(read_fasta_records(self.put("g.fa.gz", fa)), expected)
        for name, suffix in (("g.fai", "\t3\t4\t5"), ("g.fai.gz", "\t3\t4\t5\t9"),
                             ("g.sizes.gz", ""), ("g.tsv", "")):
            data = "# sizes\n#comment\n#chrom\tlength\n" + "".join(
                f"{c}\t4{suffix}\n" for c in ids)
            with self.subTest(name=name):
                self.assertEqual(read_fasta_records(self.put(name, data)), expected)
        for name in ("g.tsv.gz", "g.sizes", "g.fai"):
            self.assertEqual(read_fasta_records(self.put(name, "#B 4\n")), expected[:1])

    def test_bad_lengths_not_lost_after_good_row(self):
        for row in ("#B\t", "#B\tbad", "#B\t0", "#B\t-1", "#B\t2\t3", "#B\t4\t3\t4\t5"):
            with self.subTest(row=row), self.assertRaisesRegex(ValueError, "g.fai:2"):
                read_fasta_records(self.put("g.fai", "A\t4\n" + row))
        with self.assertRaisesRegex(ValueError, "Duplicated"):
            read_fasta_records(self.put("g.sizes", "#B 3\n#B 3\n"))
        with self.assertRaisesRegex(ValueError, "invalid FAI"):
            read_fasta_records(self.put("g.fai", "#B\t4\t3\t4\t2"))

    def test_overview_region_and_flanks(self):
        for a,b in (("A","B"), ("A","#B"), ("#A","B"), ("#A","##B"), ("A#1","B#1"), ("A","#")):
            for name in ("p.paf","p.paf.gz"):
                with self.subTest(a=a,b=b,name=name):
                    p = self.put(name, "\n" + alignment(a,b))
                    blocks = parse_paf_for_pair(p, {a:10000}, {b:10000}, 0, "X", "Y")
                    self.assertEqual([(r["upper"],r["lower"],r["pafLine"]) for r in blocks], [(a,b,2)])
                    self.assertEqual(validate_syri_paf(p)["records"], 1)
                    self.assertEqual([i for i,_,_ in checked_alignments(p)], [2])
                    audit = []
                    data = build_region_data(self.manifest(p,a,b), input_audit=audit)
                    self.assertEqual((audit[0]["records"],audit[0]["status"]), (1,"drawn"))
                    self.assertEqual(data["stats"]["paf_drawn"], 1)
                    link, = data["links"]
                    self.assertEqual([link[k] for k in ("us","ue","ls","le","paired_bp","source_line")],
                                     [100,8500,100,8500,8400,2])

    def test_mixed_records_and_bed_comments(self):
        p = self.put("p.paf", alignment("A","B") + alignment("A","#B"))
        bed = "#chrom\tstart\tend\tname\n#ignored\t0\t300\tother\nA\t0\t250\tgene\n"
        self.assertEqual(read_fasta_records(self.put("a.bed",bed)), [dict(seq_id="A",length=250,order=0)])
        m = self.manifest(p, tracks=[dict(path="a.bed",row="u",name="genes")])
        data = build_region_data(m)
        self.assertEqual([data["stats"][k] for k in ("paf_records","paf_other_sequence","paf_drawn",
                                                      "bed_records","track_items")], [2,1,1,1,1])
        self.assertEqual(data["links"][0]["source_line"], 2)
        self.assertEqual(data["tracks"][0]["items"][0]["start"], 100)

    def test_external_event_header_and_hash_id(self):
        p = self.put("p.paf", alignment("#A","#B"))
        self.put("e.tsv", "upper_chr\tupper_start\tupper_end\tlower_chr\tlower_start\tlower_end\tkind\tsource\n"
                 "#A\t200\t250\t#B\t200\t250\tforward\tannotation\n")
        m = self.manifest(p, "#A", "#B", events=[dict(path="e.tsv",upper="u",lower="l")])
        self.assertEqual([i["kind"] for i in build_region_data(m)["links"]], ["alignment","forward"])

    def test_invalid_hash_paf_is_never_empty(self):
        for row in ("# comment", "#B\t10", alignment("A","#B").replace("10000","bad",1)):
            p = self.put("p.paf.gz", alignment("A","B") + row)
            for fn in (lambda: list(iter_paf_records(p)), lambda: list(checked_alignments(p)),
                       lambda: build_region_data(self.manifest(p))):
                with self.subTest(row=row), self.assertRaisesRegex(ValueError, "p.paf.gz:2"):
                    fn()
        p = self.put("p.paf", alignment("A","#B").replace("10000=", "9999="))
        with self.assertRaisesRegex(ValueError, "p.paf:1"):
            build_region_data(self.manifest(p))

    def test_anchor_projection(self):
        p = self.put("p.paf.gz", alignment("#A","#B",100000))
        windows = [dict(species="X",chrom="#A",candidate=[40000,60000])]
        hit, = scan(windows, ["X","Y"], [p])
        self.assertEqual((hit["status"],hit["projectedCore"],hit["left"]["chr"]),
                         ("anchored",[40000,60000],"#B"))
