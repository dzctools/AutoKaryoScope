"""Measure paired-base support in centromere candidates without calling events."""
from collections import defaultdict

from .flank_anchors import projection


def intersect(a,b):
    return max(0,min(a[1],b[1])-max(a[0],b[0]))


def paired_clip(run, first, second):
    """Clip a gapless oriented pair against two intervals at once."""
    a,b,c,d,s=run
    left=max(0,first[0]-a,second[0]-c if s=="+" else d-second[1])
    right=min(b-a,first[1]-a,second[1]-c if s=="+" else d-second[0])
    if left>=right:
        return None
    x,y=(c+left,c+right) if s=="+" else (d-right,d-left)
    return a+left,a+right,x,y,s


def interval_union(items):
    out=[]
    for a,b in sorted(items):
        if out and a<=out[-1][1]:
            out[-1]=(out[-1][0],max(b,out[-1][1]))
        else:
            out.append((a,b))
    return out


def totals(runs):
    covered=[interval_union((r[i],r[i+1]) for r in runs) for i in (0,2)]
    return [sum(b-a for a,b in intervals) for intervals in covered]


def coverage_bins(runs, regions, step=20000):
    result=[]
    for i,(s,e) in zip((0,2),regions):
        bins=defaultdict(int)
        for a,b in interval_union((max(r[i],s),min(r[i+1],e)) for r in runs if r[i]<e and s<r[i+1]):
            while a<b:
                k=(a-s)//step
                stop=min(b,s+(k+1)*step)
                bins[k]+=stop-a
                a=stop
        result.append([[a,min(e,a+step),round(bins[k]/(min(e,a+step)-a),3)]
                       for k,a in enumerate(range(s,e,step))])
    return result


def summarize(runs, scopes, windows):
    core=[v for r in runs if (v:=paired_clip(r,*scopes))]
    return dict(scope=scopes,paired=len(core)>0,coveredBp=totals(core),
                pairedByStrand=[sum(r[1]-r[0] for r in core if r[4]==s) for s in "+-"],
                bins=coverage_bins(runs,windows))


def primary_edges(links):
    """One clear reciprocal best per comparative side, retaining alternatives."""
    top={}
    ties=set()
    for i,x in enumerate(links):
        if min(x["sourceBp"],x["targetBp"])<5000:
            continue
        score=(min(x["sourceFraction"],x["targetFraction"]),min(x["sourceBp"],x["targetBp"]))
        for k in ((x["source"],x["targetRow"]),(x["target"],x["sourceRow"])):
            if k not in top or score>top[k][0]:
                top[k]=(score,i)
                ties.discard(k)
            elif score==top[k][0]:
                ties.add(k)
    for i,x in enumerate(links):
        a,b=(x["source"],x["targetRow"]),(x["target"],x["sourceRow"])
        x["primary"]=any(k in top for k in (a,b)) and all(k in top and k not in ties and top[k][1]==i for k in (a,b))


def flank_only_edges(regions, direct, reports, native_lengths):
    """Keep validated positional projections separate from direct candidate alignments."""
    by_id={r["id"]:r for r in regions}
    by_coord={(r["species"],r["chr"],r["start"],r["end"]):r for r in regions}
    by_chrom=defaultdict(list)
    related=defaultdict(set)
    rows={r["species"]:r["row"] for r in regions}
    for r in regions:
        by_chrom[r["species"],r["chr"]].append(r)
    for l in direct:
        a,b=by_id[l["source"]],by_id[l["target"]]
        related[a["id"]].add((b["species"],b["chr"]))
        related[b["id"]].add((a["species"],a["chr"]))
    edges={}
    for r in reports:
        if r["status"]!="anchored" or r["leftStatus"]!="accepted" or r["rightStatus"]!="accepted":
            continue
        a=by_coord.get((r["species"],r["chrom"],*r["candidate"]))
        left,right=r["left"],r["right"]
        if a is None or not left or not right:
            continue
        _,core,status=projection(left,right)
        if status!="anchored" or core!=r["projectedCore"]:
            continue
        dest=(r["partnerSpecies"],left["chr"])
        target_row=rows.get(dest[0])
        if (target_row is None or abs(a["row"]-target_row)!=1 or dest in related[a["id"]]
                or not 0<=core[0]<core[1]<=native_lengths.get(dest,0)):
            continue
        # Use the same 50% reciprocal interval overlap as the local view.
        candidates=[b for b in by_chrom[dest] if 2*intersect(core,(b["start"],b["end"]))
                    >=max(core[1]-core[0],b["end"]-b["start"])]
        target=candidates[0]["id"] if len(candidates)==1 else None
        source=a["id"]
        key=tuple(sorted((source,target))) if target else (source,*dest,*core)
        edge=dict(source=source,sourceRow=a["row"],target=target,targetRow=target_row,
                  targetChr=dest[1],projectedStart=core[0],projectedEnd=core[1],strand=left["strand"],
                  flankBp=r["flank"],anchorBp=[left["bp"],right["bp"]],
                  anchorMapq=[left["mapq"],right["mapq"]])
        if key not in edges or min(edge["anchorBp"])>min(edges[key]["anchorBp"]):
            edges[key]=edge
    return list(edges.values())
