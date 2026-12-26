"""Combine verified sequence inventories and regional evidence, not chromosome overview links."""
import argparse
import csv
import json
import tempfile
from pathlib import Path

from .complex_regions import build_region_data
from .region_cli import export_region


def assemble(inventory, windows, links, manifests, out):
    species, seqs, indexed, by_window = {}, {}, {}, {}
    with inventory.open(encoding="utf-8") as f:
        for r in csv.DictReader(f, delimiter="\t"):
            name, chrom = r["species"], r["accession"]
            group=species.setdefault(name, {"name":name, "chroms":[]})
            key=name,chrom
            if key in indexed:
                raise ValueError(f"Duplicate inventory record {key}")
            nuclear=r["role"]=="assembled-molecule" and r["molecule"]=="Chromosome"
            obj={"id":chrom,"label":("chr"+r["chromosome"] if nuclear else chrom),
                 "role":r["role"],"molecule":r["molecule"],"length":int(r["length"]),"windows":[]}
            indexed[key]=obj
            if nuclear:
                seqs[key]=obj
                group["chroms"].append(obj)
    def attach(name,chrom,s,e,**attrs):
        key=name,chrom
        obj=indexed.get(key)
        if obj is None or not 0<=s<e<=obj["length"]:
            raise ValueError(f"Unknown assembly sequence or invalid window: {key} [{s},{e})")
        if key not in seqs:
            seqs[key]=obj
            species[name]["chroms"].append(obj)
        wkey=name,chrom,s,e
        if wkey not in by_window:
            w=dict(start=s,end=e,candidate=None,tiles=[],details=[])
            by_window[wkey]=w
            obj["windows"].append(w)
        by_window[wkey].update(attrs)
        return by_window[wkey]
    for w in windows:
        s,e=w["start"],w["end"]
        c=w.get("candidate")
        if c is not None and not s<=c[0]<c[1]<=e:
            raise ValueError("Candidate outside named window")
        for a,b,val in w.get("tiles",[]):
            if not s<=a<b<=e or (val is not None and not 0<=val<=1):
                raise ValueError("Invalid periodicity tile")
        attach(w["species"],w["chrom"],s,e,candidate=c,tiles=w.get("tiles",[]))
    local_edges=set()
    ribbons=[]
    def species_key(row):
        # Prefer the inventory identifier. Preserve the legacy display label
        # convention for manifests which did not supply a species separately.
        key = row["species"]
        if key == row["label"] and (key, row["chrom"]) not in indexed:
            return key.replace(" ", "_")
        return key

    def inventory_length(row, chrom):
        return indexed.get((species_key(row), chrom), {}).get("length")

    for i,manifest in enumerate(manifests,1):
        d=build_region_data(manifest, inventory=inventory_length)
        rows={r["id"]:r for r in d["rows"]}
        href=f"locus_{i}.html"
        export_region(manifest,out/href,"index.html",mark=True)
        for r in rows.values():
            w=attach(species_key(r),r["chrom"],r["start"],r["end"])
            w["details"].append(href)
        for p in d["stats"]["pairs"]:
            if p["paf_provided"]:
                a,b=rows[p["upper"]],rows[p["lower"]]
                local_edges.add((species_key(a),a["chrom"],a["start"],a["end"],
                                 species_key(b),b["chrom"],b["start"],b["end"]))
        for p in d["links"]:
            if p["kind"]!="alignment":
                continue
            a,b=rows[p["upper"]],rows[p["lower"]]
            ribbons.append(dict(upperSpecies=species_key(a),lowerSpecies=species_key(b),
                upperChr=a["chrom"],lowerChr=b["chrom"],us=p["us"],ue=p["ue"],ls=p["ls"],le=p["le"],
                source=f"Window alignment {i}: {p['source']}",source_line=p["source_line"],strand=p["strand"]))
    edge_lookup={}
    for u,uc,us,ue,l,lc,ls,le in local_edges:
        edge_lookup.setdefault((u,uc,l,lc),[]).append((us,ue,ls,le))
    skipped=0
    for p in links:
        u,uc,l,lc=[p[k] for k in ("upperSpecies","upperChr","lowerSpecies","lowerChr")]
        us,ue,ls,le=[p[k] for k in ("us","ue","ls","le")]
        for key,a,b in (((u,uc),us,ue),((l,lc),ls,le)):
            if key not in seqs or not any(w["start"]<=a<b<=w["end"] for w in seqs[key]["windows"]):
                raise ValueError(f"Projected PAF outside a declared window: {key} {a} {b}")
        if p["strand"] not in ("+","-") or not p["source"] or p["source_line"]<1:
            raise ValueError("Invalid alignment provenance")
        if any(a<=us and ue<=b and c<=ls and le<=d for a,b,c,d in edge_lookup.get((u,uc,l,lc),())):
            skipped+=1
            continue
        ribbons.append({k:v for k,v in p.items() if k!="cg"})
    covered={(p["upperSpecies"],p["upperChr"]) for p in ribbons} | {
        (p["lowerSpecies"],p["lowerChr"]) for p in ribbons}
    return {"title":"Complex region view","species":list(species.values()),"links":ribbons,
            "stats":{"sequences":len(seqs),"windows":len(by_window),"ribbons":len(ribbons),
                     "sequences_with_links":len(covered),"sequences_without_links":len(seqs)-len(covered),
                     "original_paf_records_drawn":len({(p["source"],p["source_line"]) for p in ribbons}),
                     "genome_fragments_superseded_by_local_alignment":skipped}}


def main(argv=None):
    from .complex_atlas_view import render_atlas
    p=argparse.ArgumentParser(prog="AutoKaryoScope region atlas",
        description="Explore all chromosome-local complex intervals together in an offline HTML atlas")
    p.add_argument("--inventory",type=Path,required=True,help="TSV: species, accession, length, role, molecule, chromosome")
    p.add_argument("--windows",type=Path,help="JSON object with windows; optional candidate and periodicity tiles")
    p.add_argument("--links",type=Path,help="JSON array of CIGAR-projected local ribbons")
    p.add_argument("--regions",type=Path,nargs="*",default=[],help="Local alignment manifests for detailed views")
    p.add_argument("-o","--output",type=Path,required=True,help="New directory")
    a=p.parse_args(argv)
    try:
        if a.output.exists():
            raise ValueError(f"Output already exists: {a.output}")
        a.output.parent.mkdir(parents=True,exist_ok=True)
        with tempfile.TemporaryDirectory(dir=a.output.parent) as tmp:
            stage=Path(tmp)/"atlas"
            stage.mkdir()
            windows=json.loads(a.windows.read_text())["windows"] if a.windows else []
            links=json.loads(a.links.read_text()) if a.links else []
            data=assemble(a.inventory,windows,links,a.regions,stage)
            (stage/"index.html").write_text(render_atlas(data),encoding="utf-8")
            (stage/"atlas.audit.json").write_text(json.dumps(data["stats"],indent=2)+"\n")
            stage.rename(a.output)
    except (ValueError,KeyError,OSError) as exc:
        p.exit(2,f"region atlas: {exc}\n")
    print(a.output/"index.html",data["stats"])
