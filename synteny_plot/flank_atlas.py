"""Publish an anchored-only complex atlas; do not change the original atlas."""
import argparse
import csv
import json
from collections import Counter, defaultdict
from pathlib import Path

from .complex_atlas import assemble
from .complex_atlas_view import render_atlas
from .complex_view import render_region_html
from .flank_anchors import overlap


def key(w):
    return w["species"],w["chrom"]


def link_keys(links):
    return {(r[s+"Species"],r[s+"Chr"]) for r in links for s in ("upper","lower")}


def publish(inventory, evidence, reports, results, baseline, out):
    base={key(w):w for w in evidence}
    data=assemble(inventory,evidence,[],[],out)
    table=defaultdict(list)
    for r in reports:
        table[r["species"],r["chrom"]].append(r)
    inventory_rows={}
    with inventory.open(encoding="utf-8") as handle:
        for r in csv.DictReader(handle,delimiter="\t"):
            inventory_rows[r["species"],r["accession"]]=r
    species={s["name"]:s for s in data["species"]}
    chroms={(s["name"],c["id"]):c for s in data["species"] for c in s["chroms"]}
    for c in chroms.values():
        c["windows"]=[]
    assigned=[]
    supported=set()
    pair_status=Counter()
    runs=[r for r in results["results"] if r["status"]=="realigned"]
    for r in results["results"]:
        for q in r["evidence"]:
            pair_status[(q["species"],q["chrom"],q["partnerSpecies"])]=r["status"]
    for case in runs:
        pair=[]
        supported.update(map(key,case["windows"]))
        for w in case["windows"]:
            k=key(w)
            if k not in chroms:
                r=inventory_rows[k]
                chroms[k]=dict(id=k[1],label=k[1],length=int(r["length"]),role=r["role"],
                               molecule=r["molecule"],windows=[])
                species[k[0]]["chroms"].append(chroms[k])
            c=chroms[k]
            core=w["core"]
            native=base.get(k)
            candidate=native.get("candidate") if native else None
            method=w["role"]
            current=next((x for x in c["windows"] if overlap(core,x["core"])>=
                         .5*max(core[1]-core[0],x["core"][1]-x["core"][0])),None)
            if current is None:
                current=dict(start=w["start"],end=w["end"],core=core,details=[],anchors=[],projections=[],
                             anchorStatus="Double-flank local alignment")
                c["windows"].append(current)
            current["start"]=min(current["start"],w["start"])
            current["end"]=max(current["end"],w["end"])
            current["anchors"].extend(a for a in w["anchors"] if a not in current["anchors"])
            if method=="Synteny projection" and core not in current["projections"]:
                current["projections"].append(core)
            if candidate and overlap(candidate,core)>=.5*max(candidate[1]-candidate[0],core[1]-core[0]):
                current.update(candidate=candidate,start=min(current["start"],candidate[0]),
                               end=max(current["end"],candidate[1]))
            current["details"].append(case["id"]+".html")
            if any(case.get("assemblyGapRuns",[])):
                current["anchorStatus"]="Double-flank local alignment; at least one paired window contains an assembly N run"
            pair.append(current)
        assigned.append((case,pair))
    for k,c in chroms.items():
        old=base.get(k)
        if not old or not old.get("candidate"):
            continue
        a,b=old["candidate"]
        if not any(w.get("candidate")==old["candidate"] for w in c["windows"]):
            statuses=[]
            for r in table[k]:
                end=pair_status.get((*k,r["partnerSpecies"]),r["status"])
                statuses.append(r["partnerSpecies"]+": "+end.replace("_"," "))
            c["windows"].append(dict(start=max(old["start"],a-50000),end=min(old["end"],b+50000),
                candidate=[a,b],anchors=[],details=[],projections=[],
                anchorStatus=("Original EasyCen window. "+"; ".join(statuses)).strip()))
        for w in c["windows"]:
            w["tiles"]=[[max(s,w["start"]),min(e,w["end"]),v] for s,e,v in old.get("tiles",[])
                        if s<w["end"] and e>w["start"]]
        c["windows"].sort(key=lambda w:w["start"])
    for case,bounds in assigned:
        rows=[]
        tracks=[]
        for i,(v,h) in enumerate(zip(case["windows"],bounds)):
            row="UL"[i]
            rows.append(dict(id=row,label=v["species"].replace("_"," "),chrom=v["chrom"],
                             start=v["start"],end=v["end"]))
            for name,items,color in (("Flank anchors",v["anchors"],"#147a6a"),
                  ("Flank-projected interval",h["projections"],"#9b6e27"),
                  ("EasyCen candidate",[h["candidate"]] if h.get("candidate") else [],"#885486")):
                drawn=[dict(start=max(a,v["start"]),end=min(b,v["end"]),label=name,color=color)
                       for a,b in items if a<v["end"] and b>v["start"]]
                if drawn:
                    tracks.append(dict(row=row,name=name,items=drawn))
        u,l=case["windows"]
        for r in case["ribbons"]:
            data["links"].append(dict(upperSpecies=u["species"],upperChr=u["chrom"],
                lowerSpecies=l["species"],lowerChr=l["chrom"],us=r["us"],ue=r["ue"],
                ls=r["ls"],le=r["le"],strand=r["strand"],source=f"{case['id']}/window.paf",
                source_line=r["source_line"],upperWindow=[bounds[0]["start"],bounds[0]["end"]],
                lowerWindow=[bounds[1]["start"],bounds[1]["end"]]))
        (out/(case["id"]+".html")).write_text(render_region_html(dict(title="50 kb flank comparison: "+
            u["chrom"]+" / "+l["chrom"],rows=rows,links=case["ribbons"],tracks=tracks,
            stats=dict(assemblyGapRuns=case.get("assemblyGapRuns",[]),
                       localFlankPairedBp=case["localFlankPairedBp"])),"index.html"),encoding="utf-8")
    oldkeys=link_keys(baseline)
    recovered=sorted(supported-oldkeys)
    data["title"]="Complex region view | 50 kb flank realignment"
    data["anchor_report"]=True
    data["stats"]={"species":len(species),"sequences":len(chroms),
        "windows":sum(len(c["windows"]) for c in chroms.values()),"aligned_sequences":len(supported),
        "ribbons":len(data["links"]),"anchor_screen":dict(Counter(r["status"] for r in reports)),
        "runs":dict(Counter(r["status"] for r in results["results"])),
        "previously_unlinked_sequences_now_with_ribbons":recovered,"minimap2":results["aligner"]}
    (out/"index.html").write_text(render_atlas(data),encoding="utf-8")
    (out/"atlas.audit.json").write_text(json.dumps(data["stats"],indent=2)+"\n")
    with (out/"comparisons.tsv").open("w",newline="") as f:
        cols=["species","chrom","partner_species","partner_chr","easycen_start0","easycen_end0",
              "left_source","left_target_chr","left_target","left_paired_bp","left_paf_line",
              "right_source","right_target_chr","right_target","right_paired_bp","right_paf_line",
              "projected_start0","projected_end0",
              "partner_easycen_start0","partner_easycen_end0","overlap_bp","gap_bp",
              "strand","left_status","right_status","anchor_status","realignment_status","source_paf"]
        writer=csv.writer(f,delimiter="\t",lineterminator="\n")
        writer.writerow(cols)
        for r in reports:
            a,b=r["left"],r["right"]
            partner=a["chr"] if r["projectedCore"] else ""
            proj=r["projectedCore"] or ["",""]
            cand=base.get((r["partnerSpecies"],partner),{}).get("candidate")
            iv=lambda v,k: "-".join(map(str,v[k])) if v else ""
            detail=lambda v:[iv(v,"src"),v["chr"],iv(v,"dst"),v["bp"],v["line"]] if v else [""]*5
            writer.writerow([r["species"],r["chrom"],r["partnerSpecies"],partner,*r["candidate"],
                *detail(a),*detail(b),*proj,*(cand or ["",""]),
                overlap(proj,cand) if cand else "",
                max(cand[0]-proj[1],proj[0]-cand[1],0) if cand else "",
                a["strand"] if partner else "",r["leftStatus"],r["rightStatus"],r["status"],
                pair_status.get((r["species"],r["chrom"],r["partnerSpecies"]),"not_run"),r["paf"]])
    with (out/"runs.tsv").open("w",newline="") as f:
        writer=csv.writer(f,delimiter="\t",lineterminator="\n")
        writer.writerow(["case","upper_species","upper_chr","upper_start0","upper_end0",
                         "lower_species","lower_chr","lower_start0","lower_end0",
                         "strand","status","local_flank_paired_bp","assembly_N_runs","paf_records","ribbons"])
        for r in results["results"]:
            places=[p for w in r["windows"] for p in (w["species"],w["chrom"],w["start"],w["end"])]
            writer.writerow([r["id"],*places,r["orientation"],r["status"],r.get("localFlankPairedBp"),
                             r.get("assemblyGapRuns"),r.get("pafRecords"),len(r["ribbons"])])
    return data["stats"]


def main(argv=None):
    p=argparse.ArgumentParser(prog="AutoKaryoScope region anchor-view")
    for name in ("inventory","windows","anchors","results"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--baseline-links",type=Path)
    p.add_argument("-o","--output",type=Path,required=True)
    a=p.parse_args(argv)
    a.output.mkdir(parents=True,exist_ok=False)
    load=lambda x:json.loads(x.read_text(encoding="utf-8"))
    print(json.dumps(publish(a.inventory,load(a.windows)["windows"],load(a.anchors),load(a.results),
                         load(a.baseline_links) if a.baseline_links else [],a.output),indent=2))
