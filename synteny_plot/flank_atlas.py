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


def _report_key(r):
    return (*key(r), *r["candidate"], r["partnerSpecies"])


def _flank_label(records):
    sizes = {r.get("flank") for r in records}
    if not sizes or None in sizes:
        return "Flank"
    if len(sizes) > 1:
        return "Variable-width flank"
    size = sizes.pop()
    return f"{size // 1000} kb flank" if size % 1000 == 0 else f"{size} bp flank"


def _partner(candidates, core):
    """An exact interval wins. Otherwise require a unique reciprocal overlap."""
    exact = [c for c in candidates if c == core]
    matches = exact or [c for c in candidates if
                        2 * overlap(c, core) >= max(c[1]-c[0], core[1]-core[0])]
    if len(matches) == 1:
        return matches[0]
    return None


def publish(inventory, evidence, reports, results, baseline, out):
    base = defaultdict(dict)
    for w in evidence:
        if w.get("candidate"):
            base[key(w)].setdefault(tuple(w["candidate"]), []).append(w)
    data=assemble(inventory,evidence,[],[],out)
    table=defaultdict(list)
    for r in reports:
        table[(*key(r), *r["candidate"])].append(r)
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
    pair_status={}
    runs=[r for r in results["results"] if r["status"]=="realigned"]
    for r in results["results"]:
        for q in r["evidence"]:
            if pair_status.setdefault(_report_key(q), r["status"]) != r["status"]:
                raise ValueError(f"Conflicting realignment statuses for {_report_key(q)}")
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
            candidate = _partner(list(base[k]), tuple(core))
            method=w["role"]
            current=next((x for x in c["windows"] if x.get("candidate")==candidate and overlap(core,x["core"])>=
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
            if candidate:
                current.update(candidate=candidate,start=min(current["start"],candidate[0]),
                               end=max(current["end"],candidate[1]))
            current["details"].append(case["id"]+".html")
            if any(case.get("assemblyGapRuns",[])):
                current["anchorStatus"]="Double-flank local alignment; at least one paired window contains an assembly N run"
            pair.append(current)
        assigned.append((case,pair))
    for k,c in chroms.items():
        for candidate, originals in base[k].items():
            a,b=candidate
            if not any(w.get("candidate")==candidate for w in c["windows"]):
                statuses=[]
                for r in table[(*k,a,b)]:
                    end=pair_status.get(_report_key(r),r["status"])
                    statuses.append(r["partnerSpecies"]+": "+end.replace("_"," "))
                c["windows"].append(dict(start=min(v["start"] for v in originals),
                    end=max(v["end"] for v in originals),candidate=candidate,
                    anchors=[],details=[],projections=[],
                    anchorStatus=("Original EasyCen window. "+"; ".join(statuses)).strip()))
        for w in c["windows"]:
            w["tiles"]=[[max(s,w["start"]),min(e,w["end"]),v]
                        for original in base[k].get(w.get("candidate"), [])
                        for s,e,v in original.get("tiles",[])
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
        (out/(case["id"]+".html")).write_text(render_region_html(dict(title=_flank_label(case["evidence"])+" comparison: "+
            u["chrom"]+" / "+l["chrom"],rows=rows,links=case["ribbons"],tracks=tracks,
            stats=dict(assemblyGapRuns=case.get("assemblyGapRuns",[]),
                       localFlankPairedBp=case["localFlankPairedBp"])),"index.html"),encoding="utf-8")
    oldkeys=link_keys(baseline)
    recovered=sorted(supported-oldkeys)
    data["title"]="Complex region view | "+_flank_label(reports)+" realignment"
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
              "strand","left_status","right_status","anchor_status","realignment_status","source_paf","partner_selection","flank_bp"]
        writer=csv.writer(f,delimiter="\t",lineterminator="\n")
        writer.writerow(cols)
        for r in reports:
            a,b=r["left"],r["right"]
            partner=a["chr"] if r["projectedCore"] else ""
            proj=r["projectedCore"] or ["",""]
            options=list(base[r["partnerSpecies"],partner]) if partner else []
            cand=_partner(options,tuple(proj)) if options else None
            selection="no_candidate"
            if cand:
                selection="exact" if cand==tuple(proj) else "unique_reciprocal_overlap"
            elif len(options)==1:
                # Keep the historical single-partner gap measurement.
                cand=options[0]
                selection="only_candidate_below_overlap_threshold"
            elif options:
                selection="no_unique_match"
            iv=lambda v,k: "-".join(map(str,v[k])) if v else ""
            detail=lambda v:[iv(v,"src"),v["chr"],iv(v,"dst"),v["bp"],v["line"]] if v else [""]*5
            writer.writerow([r["species"],r["chrom"],r["partnerSpecies"],partner,*r["candidate"],
                *detail(a),*detail(b),*proj,*(cand or ["",""]),
                overlap(proj,cand) if cand else "",
                max(cand[0]-proj[1],proj[0]-cand[1],0) if cand else "",
                a["strand"] if partner else "",r["leftStatus"],r["rightStatus"],r["status"],
                pair_status.get(_report_key(r),"not_run"),r["paf"],selection,r.get("flank")])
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
