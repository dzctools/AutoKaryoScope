"""Boundary checks for PAF evidence, coordinate geometry and ASA constraints."""
from collections import Counter
from pathlib import Path
import random
from tempfile import TemporaryDirectory
from types import SimpleNamespace
import unittest

from synteny_plot import asa, autotune, filters
from synteny_plot.paf import parse_paf_for_pair

METHODS = ("synteny-guided", "information-constrained", "synteny-constrained")


def line(x, y, qspan, tspan, matches, length, cg, *, strand="-", tp="P", mq=60, lower="Q"):
    fields = [lower, 20_000_000, y, y+qspan, strand, "T", 20_000_000, x, x+tspan,
              matches, length, mq, "tp:A:"+tp]
    if cg is not None:
        fields.append("cg:Z:"+cg)
    return "\t".join(map(str, fields))


def parse(lines, **options):
    with TemporaryDirectory() as tmp:
        path = Path(tmp)/"pair.paf"
        path.write_text("\n".join(lines)+"\n")
        return parse_paf_for_pair(path, {"T": 20_000_000}, {"Q": 20_000_000, "Y": 20_000_000},
                                  0, "T", "Q", min_identity=0, retain_asa_geometry=True,
                                  **dict(dict(min_block=0), **options))


class PafBoundaries(unittest.TestCase):
    def test_impossible_counts_rejected_before_any_filter(self):
        for q,t,m,n,cg in [(10,9,10,10,"9M1I"), (9,10,10,10,None), (4,4,4,5,"4=")]:
            with self.subTest(cigar=cg), self.assertRaisesRegex(ValueError, "pair.paf:1:"):
                parse([line(0,0,q,t,m,n,cg)], min_block=1_000_000)

    def test_cigar_identity_bounds_and_unknown_matches(self):
        for cg,matches,columns,valid in [
            ("100X",100,100,False), ("100=",99,100,False), ("80=15M5X",96,100,False),
            ("80=15M5X",79,100,False), ("80=15M5X",95,100,True), ("80=15M5X",80,100,True),
            ("100M",42,100,True), ("100=",100,100,True), ("",99,100,False),
            ("cg:Z:100M",99,100,False),
            ("99=1X\tnn:i:1",99,99,True), ("100M\tnn:i:1\tnn:i:1",98,99,False),
        ]:
            block, = parse([line(0,0,100,100,matches,columns,cg)])
            self.assertEqual(block["asaGeometry"], "exact_direction_labelled" if valid else
                             "endpoint_proxy_invalid_cigar", cg)
            if not valid:
                self.assertFalse(asa._trusted_local_row(block))
                self.assertNotIn("_asa_segments", block)
        skipped, = parse([line(0,0,10,20,10,10,"5=10N5=")])
        self.assertEqual(asa.information_metrics([skipped])["exact_union_bp"],10)

    def test_decisions_never_use_five_decimal_display_identity(self):
        for m in (949999, 950000, 950001):
            raw = parse([line(0,0,1000000,1000000,m,1000000,"1000000M")])
            self.assertEqual(raw[0]["identity"], m/1000000)
            self.assertEqual(bool(filters.filter_blocks_basic(raw,min_identity=.95)),m >= 950000)
            for method in METHODS:
                _,p,*_ = asa.run_asa(raw,method=method)
                self.assertEqual(p["local_protection"]["protected_count"],int(m>=950000))

    def test_empty_scope_is_not_a_measured_retention(self):
        pair = parse([line(0,0,10,10,10,10,"10=")])
        for raw,status in [([], "empty_input"),(pair,"empty_admission")]:
            for method in METHODS:
                args = SimpleNamespace(asa_min_block_explicit=True, min_block=11)
                kept,p,*_ = asa.run_asa(raw,args,method=method)
                self.assertEqual(kept,[])
                self.assertEqual(p["admission"]["status"],status)
                self.assertFalse(p["retention_defined"])


class CoordinateOracle(unittest.TestCase):
    def test_paired_unions_and_cross_strand_intersections(self):
        rng = random.Random(917)
        for _ in range(80):
            rows, directed, counts = [], set(), Counter()
            for j in range(rng.randrange(2,14)):
                ops = [(rng.randint(1,3),rng.choice("M=XIDN")) for _ in range(6)]+[(2,"M")]
                x,y=rng.randrange(9),rng.randrange(9)
                strand=rng.choice("+-")
                qspan=sum(n for n,c in ops if c in "M=XI")
                tspan=sum(n for n,c in ops if c in "M=XDN")
                length=sum(n for n,c in ops if c!="N")
                matches=sum(n for n,c in ops if c in "=M")
                rows.append(line(x,y,qspan,tspan,matches,length,"".join(str(n)+c for n,c in ops),strand=strand))
                t,q=x,y if strand=="+" else y+qspan-1
                for n,c in ops:
                    for _ in range(n):
                        if c in "M=X":
                            directed.add((t,q,strand))
                            counts[t,q]+=1
                        t+=int(c!="I")
                        if c in "M=XI":
                            q+=1 if strand=="+" else -1
            raw=parse(rows)
            result=asa.information_metrics(raw)
            self.assertEqual(result["exact_union_bp"],len(directed))
            self.assertEqual(result["exact_unstranded_union_bp"],len(counts))
            self.assertEqual(result["cross_direction_intersections_bp"],len(directed)-len(counts))
            self.assertEqual(result["exact_paired_bp"],sum(counts.values()))
            canonical,_=asa.deduplicate(raw)
            self.assertEqual(asa.information_metrics(canonical)["exact_union_bp"],len(directed))

    def test_guided_change_counts_use_one_vote_per_directed_path(self):
        paths=parse([line(0,0,10,10,9,11,cg) for cg in
                     ("2=1I2=1D5=", "3=1I1=1D5=", "2=1I2=1D5=")])
        for data in (paths,paths[::-1]):
            canonical=asa._guided_equivalents(data)
            self.assertEqual(len(canonical),2)
            keys=[(0,"T","Q")]
            initial=autotune._gain_metrics(canonical[:1],keys,canonical_ids=True)
            changed=autotune._gain_metrics(canonical,keys,initial["dominant_keys"],canonical_ids=True)
            self.assertEqual(changed["delta_dominant_blocks"],1)
            self.assertEqual(len(changed["dominant_keys"]),2)


class NestedEvidence(unittest.TestCase):
    def test_trusted_subpath_under_weak_extension(self):
        outer = [line(x,x,3_000_000,3_000_000,3_000_000,3_000_000,"3000000=",strand="+")
                 for x in (0,8_000_000)]
        for strand in "+-":
            for indel in (False,True):
                cg="80000=100I100D119900=" if indel else "200000="
                cols,matched=(200100,199900) if indel else (200000,200000)
                short=line(4_000_000,4_000_000,200000,200000,matched,cols,cg,strand=strand)
                for kind,mq in (("S",60),("P",0),("P",60)):
                    long=line(3_999_900,3_999_900,200200,200200,matched+200,cols+200,
                              "100="+cg+"100=",strand=strand,tp=kind,mq=mq)
                    rows=parse(outer+[short,short,long])
                    for method in METHODS:
                        kept,p,*_=asa.run_asa(rows,method=method)
                        protected=set(p["local_protection"]["protected_alignment_ids"])
                        selected=[b for b in kept if b["alignmentId"] in protected and b["upperStart"] in (4000000,3999900)]
                        self.assertEqual(len(selected),1,(kind,mq,method))
                        self.assertEqual(selected[0]["upperStart"],3999900 if kind=="P" and mq==60 else 4000000)
                        args=SimpleNamespace(asa_min_block_explicit=True,min_block=cols+1)
                        excluded,*_=asa.run_asa(rows,args,method=method)
                        self.assertFalse(any(b["upperStart"]==4000000 for b in excluded))
