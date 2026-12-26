"""Locate corresponding complex windows from paired, high-confidence PAF flank anchors."""
import argparse
import json
from collections import defaultdict
from pathlib import Path

from .complex_regions import _lines, _project
from .paf import parse_paf_fields, validate_paf_cigar


def checked_alignments(path):
    declared = {}
    for line, fields in _lines(path):
        context = f"PAF {path}:{line}"
        row = parse_paf_fields(fields, context, declared)
        cigar = validate_paf_cigar(row, context)
        if cigar is not None:
            yield line, fields, cigar


def overlap(a, b):
    return max(0, min(a[1], b[1])-max(a[0], b[0]))


def clips(f, cg, axis, flank, opposite=None):
    a,b,c,d=map(int,(f[7],f[8],f[2],f[3]))
    t,q={"start":a,"end":b},{"start":c,"end":d}
    if axis == 0:
        t=dict(start=flank[0],end=flank[1])
        if opposite is not None:
            q=dict(start=opposite[0],end=opposite[1])
    else:
        q=dict(start=flank[0],end=flank[1])
        if opposite is not None:
            t=dict(start=opposite[0],end=opposite[1])
    segments,_=_project(cg,a,b,c,d,f[4],t,q,1000)
    for x in segments:
        if axis==0:
            yield (x["us"],x["ue"]),(x["ls"],x["le"]),x["paired_bp"]
        else:
            yield (x["ls"],x["le"]),(x["us"],x["ue"]),x["paired_bp"]


def ranked(hits, core_edge, side, min_bp, min_mapq):
    good=[h for h in hits if h["bp"]>=min_bp and min_mapq<=h["mapq"]<255
          and h["identity"]>=.90 and abs(h["src"][1-side]-core_edge)<=10000]
    good.sort(key=lambda h:(-h["bp"],-h["mapq"],-h["identity"],h["line"]))
    if not good:
        return None,"no_high_confidence_anchor"
    best=good[0]
    for h in hits:
        if h["bp"]<max(12000,best["bp"]*.60) or overlap(h["src"],best["src"])<h["bp"]*.5:
            continue
        if (h["chr"],h["strand"])!=(best["chr"],best["strand"]) or (
            overlap(h["dst"],best["dst"])<min(h["dst"][1]-h["dst"][0],best["dst"][1]-best["dst"][0])*.5
        ):
            return None,"competing_paf_placement"
    return best,"accepted"


def projection(left,right):
    if (left["chr"],left["strand"])!=(right["chr"],right["strand"]):
        return None,None,"discordant_chromosome_or_direction"
    first,second=(left,right) if left["strand"]=="+" else (right,left)
    if first["dst"][1]>=second["dst"][0]:
        return None,None,"discordant_order_or_overlapping_anchors"
    return [first["dst"][0],second["dst"][1]],[first["dst"][1],second["dst"][0]],"anchored"


def scan(windows, species, pafs, flank=50000, min_bp=25000, min_mapq=40):
    """Evaluate each candidate against each neighboring assembly in both directions."""
    indexed=defaultdict(list)
    for i,w in enumerate(windows):
        if w.get("candidate"):
            indexed[w["species"],w["chrom"]].append(i)
    report=[]
    for u,l,path in zip(species,species[1:],pafs):
        hits=defaultdict(list)
        for line,f,cg in checked_alignments(path):
            for axis,sp,chrom,c0,c1,length,dest in (
                (0,u,f[5],f[7],f[8],f[6],f[0]),(1,l,f[0],f[2],f[3],f[1],f[5])):
                indices=indexed.get((sp,chrom))
                if not indices:
                    continue
                s,e,n=int(c0),int(c1),int(length)
                for i in indices:
                    a,b=windows[i]["candidate"]
                    for side,span in enumerate(((max(0,a-flank),a),(b,min(n,b+flank)))):
                        if not overlap((s,e),span):
                            continue
                        for src,dst,bp in clips(f,cg,axis,span):
                            if bp>=12000:
                                hits[i,side].append(dict(chr=dest,strand=f[4],src=src,dst=dst,bp=bp,
                                    mapq=int(f[11]),identity=int(f[9])/max(1,int(f[10])),line=line))
        for i,w in enumerate(windows):
            sp=w["species"]
            if sp not in (u,l) or not w.get("candidate"):
                continue
            a,b=w["candidate"]
            left,ls=ranked(hits[i,0],a,0,min_bp,min_mapq)
            right,rs=ranked(hits[i,1],b,1,min_bp,min_mapq)
            dest,core,state=projection(left,right) if left and right else (None,None,"unresolved")
            report.append(dict(pair=[u,l],paf=str(path),species=sp,chrom=w["chrom"],
                partnerSpecies=l if sp==u else u,candidate=[a,b],left=left,right=right,
                leftStatus=ls,rightStatus=rs,status=state,destination=dest,projectedCore=core,
                flank=flank,minAnchorBp=min_bp,minMapq=min_mapq))
    return report


def main(argv=None):
    p=argparse.ArgumentParser(prog="AutoKaryoScope region anchors")
    p.add_argument("--windows",type=Path,required=True)
    p.add_argument("--species",nargs="+",required=True)
    p.add_argument("--pafs",type=Path,nargs="+",required=True)
    p.add_argument("--flank",type=int,default=50000)
    p.add_argument("--min-anchor-bp",type=int,default=25000)
    p.add_argument("--min-mapq",type=int,default=40)
    p.add_argument("-o","--output",type=Path,required=True)
    a=p.parse_args(argv)
    if len(a.species)!=len(a.pafs)+1 or len(set(a.species))!=len(a.species):
        p.error("provide distinct species in order and one target/query PAF per adjacent pair")
    if not 12000<=a.min_anchor_bp<=a.flank or not 0<=a.min_mapq<255 or a.output.exists():
        p.error("invalid anchor thresholds or output already exists")
    try:
        records = scan(json.loads(a.windows.read_text())["windows"], a.species, a.pafs,
                       a.flank, a.min_anchor_bp, a.min_mapq)
    except (ValueError, OSError, KeyError) as exc:
        p.error(str(exc))
    with a.output.open("x",encoding="utf-8") as dest:
        json.dump(records,dest)
        dest.write("\n")
