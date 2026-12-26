"""Quality-check flank anchors, then realign only the windows they bracket."""
import argparse
import json
import re
import subprocess
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

from .complex_regions import build_region_data
from .flank_anchors import checked_alignments, clips, overlap
from .region_align import _window
from .native_fasta import fresh_indexes


def locations(r):
    c=r["candidate"]
    left,right=r["left"],r["right"]
    src={"species":r["species"],"chrom":r["chrom"],"core":c,
         "start":min(left["src"][0],c[0]),"end":max(right["src"][1],c[1]),
         "anchors":[left["src"],right["src"]],"role":"EasyCen"}
    dst={"species":r["partnerSpecies"],"chrom":left["chr"],"core":r["projectedCore"],
         "start":r["destination"][0],"end":r["destination"][1],
         "anchors":[left["dst"],right["dst"]],"role":"Synteny projection"}
    return [src,dst] if src["species"]==r["pair"][0] else [dst,src]


def plan(records):
    accepted=sorted((r for r in records if r["status"]=="anchored"),
                    key=lambda r:-sum(r[s]["bp"] for s in ("left","right")))
    groups=defaultdict(list)
    for r in accepted:
        loc=locations(r)
        key=tuple((a["species"],a["chrom"]) for a in loc)
        match=next((x for x in groups[key] if r["left"]["strand"]==x["orientation"] and
                    all(overlap(a["core"],b["core"]) >= .5*max(a["core"][1]-a["core"][0],b["core"][1]-b["core"][0])
                        for a,b in zip(loc,x["windows"]))),None)
        if match is None:
            groups[key].append(dict(windows=loc,orientation=r["left"]["strand"],evidence=[r]))
        else:
            match["evidence"].append(r)
    return [dict(c,id=f"pair_{i:03d}") for i,c in enumerate(
        (c for eq in groups.values() for c in eq),1)]


def complexity(seq):
    # Ambiguous sequence and repetitive 21-mers weaken a flank, even if MAPQ is high.
    clean=sum(seq.count(c) for c in (b"A",b"C",b"G",b"T"))
    if not seq or clean/len(seq)<.99:
        return None
    words=[seq[i:i+21] for i in range(len(seq)-20)]
    return len(set(words))/len(words) if words else 0


def aligned_anchors(paf, windows, orientation):
    """Check that local alignment independently recovers each of the expected flanks."""
    intervals=[[],[]]
    for _,f,cg in checked_alignments(paf):
        if f[4]!=orientation or not 20<=int(f[11])<255:
            continue
        for side,(a,b) in enumerate(zip(windows[0]["anchors"],windows[1]["anchors"])):
            a=[p-windows[0]["start"] for p in a]
            b=[p-windows[1]["start"] for p in b]
            for _,_,bp in clips(f,cg,0,a,b):
                if bp>=10000:
                    intervals[side].append(bp)
    return [max(v,default=0) for v in intervals]


def realign(case, out, fasta, minimap, samtools, threads, timeout, max_window, indexes=None):
    result=dict(case,status="error",ribbons=[])
    d=out/case["id"]
    d.mkdir()
    ww=case["windows"]
    if any(w["end"]-w["start"]>max_window for w in ww):
        return dict(result,status="window_exceeds_run_limit")
    values=[]
    gaps=[]
    try:
        rows=[]
        for w,letter in zip(ww,"UL"):
            row=dict(id=letter,label=w["species"].replace("_"," "),chrom=w["chrom"],
                     start=w["start"],end=w["end"],fasta=fasta[w["species"]])
            seq=_window(row,d,samtools,indexes)
            gaps.append(sum(1 for _ in re.finditer(b"N{100,}",seq)))
            for s,e in w["anchors"]:
                values.append(complexity(seq[s-w["start"]:e-w["start"]]))
            if any(z is None or z<.80 for z in values):
                return dict(result,status="low_complexity_or_ambiguous_flank",anchorComplexity=values)
            (d/(letter+".fa")).write_bytes(b">"+letter.encode()+b"\n"+b"\n".join(
                seq[j:j+80] for j in range(0,len(seq),80))+b"\n")
            row.pop("fasta")
            rows.append(row)
        cmd=[minimap,"-x","asm20","-c","--eqx","--secondary=no","-t",str(threads),"U.fa","L.fa"]
        (d/"command.json").write_text(json.dumps(cmd)+"\n")
        with (d/"window.paf").open("wb") as f,(d/"minimap2.log").open("wb") as log:
            subprocess.run(cmd,cwd=d,stdout=f,stderr=log,check=True,timeout=timeout)
        manifest=d/"region.json"
        manifest.write_text(json.dumps(dict(title="Double-flank local alignment",rows=rows,
                            pairs=[dict(upper="U",lower="L",paf="window.paf",space="window")])))
        data=build_region_data(manifest)
        sides=aligned_anchors(d/"window.paf",ww,case["orientation"])
        return dict(result,status="realigned" if all(sides) else "local_alignment_did_not_recover_both_flanks",
                    anchorComplexity=values,localFlankPairedBp=sides,assemblyGapRuns=gaps,
                    pafRecords=data["stats"]["paf_records"],
                    ribbons=data["links"] if all(sides) else [])
    except subprocess.TimeoutExpired:
        return dict(result,status="local_alignment_timeout",anchorComplexity=values)
    except (OSError,KeyError,ValueError,subprocess.CalledProcessError) as exc:
        return dict(result,status="error",message=str(exc))


def main(argv=None):
    p=argparse.ArgumentParser(prog="AutoKaryoScope region anchor-align")
    p.add_argument("--anchors",type=Path,required=True)
    p.add_argument("--genomes",type=Path,required=True)
    p.add_argument("--minimap2",default="minimap2")
    p.add_argument("--samtools",default="samtools")
    p.add_argument("--threads",type=int,default=2)
    p.add_argument("--workers",type=int,default=1)
    p.add_argument("--timeout",type=int,default=120)
    p.add_argument("--max-window",type=int,default=25000000)
    p.add_argument("-o","--output",type=Path,required=True)
    a=p.parse_args(argv)
    if min(a.threads,a.workers,a.timeout,a.max_window)<1 or a.output.exists():
        p.error("invalid limits or output already exists")
    anchor=json.loads(a.anchors.read_text())
    genome=json.loads(a.genomes.read_text())
    genome={k:str((a.genomes.parent/v).resolve()) for k,v in genome.items()}
    cases=plan(anchor)
    version=subprocess.check_output([a.minimap2,"--version"],text=True).strip()
    a.output.mkdir(parents=True)
    paths = [genome[w["species"]] for c in cases for w in c["windows"]]
    with fresh_indexes(paths, a.samtools, a.output) as indexes, ThreadPoolExecutor(max_workers=a.workers) as pool:
        futures={pool.submit(realign,c,a.output,genome,a.minimap2,a.samtools,a.threads,a.timeout,a.max_window,indexes):c["id"]
                 for c in cases}
        from concurrent.futures import as_completed
        results={}
        for f in as_completed(futures):
            v=f.result()
            results[v["id"]]=v
            with (a.output/v["id"]/"result.json").open("x") as handle:
                json.dump(v,handle)
            print(v["id"],v["status"],len(v["ribbons"]),flush=True)
    with (a.output/"results.json").open("x") as handle:
        json.dump(dict(aligner=version,results=[results[c["id"]] for c in cases]),handle)
