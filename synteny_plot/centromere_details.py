"""Build an offline, source-aware centromere detail companion for an HTML bundle."""

import argparse
import base64
import copy
import csv
import hashlib
import gzip
import json
import re
import shutil
import sys
from collections import defaultdict
from pathlib import Path
from urllib.parse import unquote

from .annotation_bundle import CATALOG_SLOT, render_imported_tracks, _slot, _update, _dump
from .annotation_inputs import REPEATS, candidate_files, read_candidates, repeat_path, _text
from .matrix_provenance import validate_matrix_provenance


def read_bundle(bundle, overview_name="dolphin.overview.html", complex_name="dolphin.html"):
    overview = (bundle / overview_name).read_text(encoding="utf-8")
    genomes, _ = _slot(overview, r"^const GENOMES = (.+);$")
    config, span = _slot(overview, r"^const CONFIG = (.+);$")
    path = bundle / complex_name
    if path.is_file():
        catalog, _ = _slot(path.read_text(encoding="utf-8"),
                           CATALOG_SLOT)
    else:
        catalog = dict(species=[], links=[])
    return overview, genomes, config, span, catalog


def _gff_candidates(path, feature_types=None):
    allowed = {x.lower() for x in feature_types} if feature_types else {
        "centromere", "centromeric_region", "candidate_centromere"}
    with _text(path) as handle:
        for line_no, line in enumerate(handle, 1):
            if line.startswith("##FASTA"):
                break
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) != 9:
                raise ValueError(f"{path}:{line_no}: expected nine GFF columns")
            if f[2].lower() not in allowed:
                continue
            attrs = dict(x.split("=", 1) for x in f[8].split(";") if "=" in x)
            yield f[0], int(f[3])-1, int(f[4]), unquote(attrs.get("Name", attrs.get("ID", f[2]))), f[5]


def add_sources(config, genomes, sources, gff_feature_types=None):
    """Tool-specific native readers, or explicitly labeled BED/GFF adapters."""
    from .repeat_annotations import iter_quartet_details
    names = {g["label"]: i for i, g in enumerate(genomes)}
    regions = config.setdefault("centromeres", {}).setdefault("regions", [])
    lengths = {g["label"]: {r["seq_id"]: r["length"] for r in g["records"]} for g in genomes}
    existing = {(r["row"], r["chr"], r["start"], r["end"], r.get("importTool", "easycen"))
                for r in regions}
    for declared, species, source in sources:
        fmt, _, label = declared.partition(":")
        if fmt not in {"easycen", "quartet", "bed", "gff", "trf-density"}:
            raise ValueError("Unknown candidate format; use easycen, quartet, trf-density, bed:TOOL or gff:TOOL")
        if species not in names:
            raise ValueError(f"Unknown genome label: {species}")
        path = Path(source)
        files = ([path/"candidates.bed"] if fmt=="trf-density" and path.is_dir() else
                 [path] if path.is_file() else candidate_files(fmt, path, species, explicit=True))
        if not files:
            raise ValueError(f"No {fmt} candidate files: {path}")
        matched = 0
        for f in files:
            extra = list(iter_quartet_details(f)) if fmt == "quartet" else []
            if fmt == "trf-density":
                report=f.parent/"candidates.json"
                if not report.is_file():
                    raise ValueError("TRF-density import requires candidates.json alongside candidates.bed")
                extra=json.loads(report.read_text())
                if any(x.get("species")!=species for x in extra):
                    raise ValueError("TRF-density species mismatch")
            rows = _gff_candidates(f, gff_feature_types) if fmt == "gff" else read_candidates("bed" if fmt=="trf-density" else fmt, f, species)
            for chrom, a, b, name, score in rows:
                size = lengths[species].get(chrom)
                if size is None:
                    raise ValueError(f"{f}: unknown sequence {species}/{chrom}; use matching assembly IDs")
                if not 0 <= a < b <= size:
                    raise ValueError(f"{f}: invalid interval {chrom}:{a}-{b} for {size} bp")
                matched += 1
                tool = label or fmt
                key = (names[species], chrom, a, b, tool)
                if key in existing:
                    continue
                existing.add(key)
                token = hashlib.sha256(json.dumps(key).encode()).hexdigest()[:16]
                regions.append(dict(id="candidate:"+token, row=names[species], species=species,
                                    chr=chrom, start=a, end=b, name=name or tool, importTool=tool,
                                    inputFormat=fmt, inputFile=str(f), score=score,
                                    gffFeatureTypes=(sorted(gff_feature_types) if gff_feature_types else
                                        ["candidate_centromere", "centromere", "centromeric_region"]) if fmt == "gff" else None,
                                    predictorDetails=[x for x in extra if x.get("chr")==chrom
                                                      and (x.get("candidate") or x).get("start")==a
                                                      and (x.get("candidate") or x).get("end")==b],
                                    markerColor={"quartet":"#e77645", "easycen":"#ffd43b"}.get(fmt,"#2a9e88")))
        if not matched:
            raise ValueError(f"No candidate records matched from {path}")


def make_candidates(genomes, config, catalog, flank=50_000):
    chroms = {(s["name"], c["id"]): c for s in catalog.get("species", []) for c in s["chroms"]}
    originals = {}
    context = {tuple(x["window"]): x.get("tracks", []) for x in catalog.get("context", [])}
    for o in catalog.get("originals", []):
        for sig, row_id in zip(o["keys"], o["rowIds"]):
            originals[tuple(sig)] = [t for t in o["tracks"] if t["row"] == row_id]
    lengths = {g["label"]: {r["seq_id"]:r["length"] for r in g["records"]} for g in genomes}
    candidates = []
    ids = set()
    for r in config.get("centromeres", {}).get("regions", []):
        species = genomes[r["row"]]["label"]
        a, b, chrom = r["start"], r["end"], r["chr"]
        size = lengths[species].get(chrom)
        if size is None or not 0 <= a < b <= size or r["id"] in ids:
            raise ValueError(f"Invalid or duplicate native candidate: {r}")
        ids.add(r["id"])
        c = chroms.get((species, chrom), {})
        windows = [w for w in c.get("windows", []) if w["start"] <= a and b <= w["end"]]
        w = min(windows, key=lambda x:(x["start"] != r.get("windowStart"), x["end"]-x["start"])) if windows else {
            "start":max(0,a-flank), "end":min(size,b+flank)}
        key = (species, chrom, w["start"], w["end"])
        tracks = copy.deepcopy(w.get("importedTracks", []) + originals.get(key, []))
        track_names = {t["name"] for t in tracks}
        tracks.extend(copy.deepcopy(t) for t in context.get(key, []) if t["name"] not in track_names)
        tool = r.get("importTool", "easycen" if "easycen" in r.get("name", "").lower() or
                     w.get("tiles") or r.get("easycenStats") else "unspecified")
        candidates.append(dict(id=r["id"], species=species, chr=chrom, chrLabel=c.get("label",chrom),
                               start=a, end=b, tool=tool, name=r.get("name",tool),
                               source=r.get("inputFile", "Existing bundle candidate annotation"),
                               score=r.get("score"), stats=r.get("easycenStats", {}),
                               predictorDetails=r.get("predictorDetails", []),
                               window=dict(start=w["start"],end=w["end"]),
                               periodicity=w.get("tiles", []), tracks=tracks,
                               repeats=[], repeatSummary=[], sources=[], notes=[]))
    return candidates, lengths


def _clipped(link, u, v):
    a, b = link["us"], link["ue"]
    p, q = (link["le"],link["ls"]) if link["strand"]=="-" else (link["ls"],link["le"])
    if b <= a or p == q:
        raise ValueError("Invalid catalog alignment interval")
    f0, f1 = (v["start"]-p)/(q-p), (v["end"]-p)/(q-p)
    lo = max(0, (u["start"]-a)/(b-a), min(f0,f1))
    hi = min(1, (u["end"]-a)/(b-a), max(f0,f1))
    if lo >= hi:
        return None
    result = {k:link[k] for k in ("strand","identity","mapq","evidence","source","source_line") if k in link}
    aa, bb = p+lo*(q-p), p+hi*(q-p)
    result.update(us=round(a+lo*(b-a)),ue=round(a+hi*(b-a)),ls=round(min(aa,bb)),le=round(max(aa,bb)),
                  coordinateMethod="Linear interpolation of supplied PAF fragment endpoints")
    if result["us"] >= result["ue"] or result["ls"] >= result["le"]:
        return None
    return result


def make_comparisons(candidates, catalog):
    indexed = defaultdict(list)
    for c in candidates:
        indexed[c["species"],c["chr"]].append(c)
    comparisons = {}
    for link in catalog.get("links", []):
        for u in indexed[link["upperSpecies"],link["upperChr"]]:
            for v in indexed[link["lowerSpecies"],link["lowerChr"]]:
                # Overview fragments already clipped to a specific window pair
                # must not leak into other overlapping windows on this chromosome.
                if any(k in link and list(link[k]) != [c["window"]["start"], c["window"]["end"]]
                       for k, c in (("upperWindow", u), ("lowerWindow", v))):
                    continue
                part = _clipped(link,u["window"],v["window"])
                if part is None:
                    continue
                key = u["id"],v["id"]
                if key not in comparisons:
                    comparisons[key] = dict(id=f"comparison:{len(comparisons)+1}",upperId=key[0],lowerId=key[1],
                        upper=dict(species=u["species"],chr=u["chr"],**u["window"]),
                        lower=dict(species=v["species"],chr=v["chr"],**v["window"]), links=[],
                        method="Existing local PAF fragments; approximate endpoint clipping; not repeat-copy orthology")
                comparisons[key]["links"].append(part)
    return list(comparisons.values())


def add_repeats(candidates, lengths, root, sources):
    from .repeat_annotations import iter_repeat_features, normalise_chunk_feature, summarize_repeats
    indexed = defaultdict(list)
    for c in candidates:
        indexed[c["species"], c["chr"]].append(c)
    jobs = list(sources)
    if root:
        for sp in lengths:
            for sub, title, color, stem in REPEATS:
                path = repeat_path(root, sp, sub, stem)
                if path:
                    jobs.append((sp,title,path))
                else:
                    for c in candidates:
                        if c["species"] == sp:
                            c["sources"].append(dict(name=title,path=str(root/sp/sub),status="not supplied"))
    audit = []
    for sp, title, path in jobs:
        if sp not in lengths:
            raise ValueError(f"Repeat annotation has unknown species {sp}")
        path = Path(path)
        n = matched = unknown = outside = 0
        count_by_candidate = defaultdict(int)
        for item in iter_repeat_features(path):
            n += 1
            item = normalise_chunk_feature(item,lengths[sp])
            if item is None:
                unknown += 1
                continue
            before = matched
            item["source"] = title
            for c in indexed[sp,item["chr"]]:
                if item["start"] < c["window"]["end"] and item["end"] > c["window"]["start"]:
                    c["repeats"].append(item)
                    count_by_candidate[c["id"]] += 1
                    matched += 1
            outside += int(before == matched)
        status = ("empty" if n == 0 else "unknown_sequence" if unknown == n else
                  "outside_windows" if not matched else "loaded")
        counts = dict(inputRecords=n, unknownSequenceRecords=unknown, outsideWindowRecords=outside,
                      assignedRecords=n-unknown-outside, windowAssignments=matched)
        for c in candidates:
            if c["species"] == sp:
                hits = count_by_candidate[c["id"]]
                local = status if hits or status in {"empty", "unknown_sequence"} else "no hits"
                c["sources"].append(dict(name=title, path=str(path), status=local, records=hits, **counts))
                if local == "unknown_sequence":
                    c["notes"].append(f"{title}: no input sequence matched this assembly ({unknown} records).")
        audit.append(dict(species=sp, source=title, path=str(path), status=status, **counts))
    for c in candidates:
        c["repeats"].sort(key=lambda f:(f["start"],f["end"],f.get("source","")))
        summary_records = (dict(f,name="Reported period: "+str(f["period"])+" bp")
                           if f.get("period") and f.get("type")=="TandemRepeat" else f for f in c["repeats"])
        c["repeatSummary"] = summarize_repeats(summary_records,c["start"],c["end"])
        c["notes"].append("Repeat coverage uses interval unions per group within the native candidate. Groups and annotation sources can overlap.")
        if not c["repeats"]:
            c["notes"].append("No detailed repeat annotations supplied in this window; existing coverage tracks are not repeat family calls.")
    return audit


def _link_overview(page, config, span, href):
    """Override navigation only; native coordinates, row order and turns are unchanged."""
    page = _update(page,span,config)
    script = r'''<script id="centromere-detail-navigation">
(()=>{
  const go=event=>{
    if(event.type==="keydown"&&!['Enter',' '].includes(event.key))return;
    const dot=event.target.closest?.('[data-region-id]');
    if(!dot)return;
    event.preventDefault();event.stopImmediatePropagation();
    const id=dot.getAttribute('data-region-id');
    location.assign(__HREF__+'#'+new URLSearchParams({id}));
  };
  document.addEventListener('click',go,true);document.addEventListener('keydown',go,true);
  const label=()=>document.querySelectorAll('[data-region-id]').forEach(dot=>{
    dot.setAttribute('tabindex','0');dot.setAttribute('role','link');dot.style.cursor='pointer';
    dot.setAttribute('aria-label','Open centromere details: '+dot.getAttribute('data-region-id'));
  });
  label();new MutationObserver(label).observe(document.querySelector('svg')||document.body,{childList:true,subtree:true});
})();</script>'''.replace("__HREF__",_dump(href))
    page = re.sub(r'<script id="centromere-detail-navigation">.*?</script>',"",page,flags=re.S)
    if "</body>" not in page:
        raise ValueError("Overview HTML is missing its closing body tag")
    return page.replace("</body>",script+"\n</body>",1)


def build_details(bundle, output, *, sources=(), repeat_root=None, repeat_sources=(), matrices=None,
                  overview_name="dolphin.overview.html", complex_name="dolphin.html", flank=50_000, position_audits=None,
                  gff_feature_types=None):
    from .centromere_detail_view import render_detail
    from .centromere_ordered import summarize_comparison
    if output.exists() or output.resolve().is_relative_to(bundle.resolve()):
        raise ValueError("Choose a new output directory outside the source bundle")
    page, genomes, config, span, catalog = read_bundle(bundle,overview_name,complex_name)
    before = copy.deepcopy({k:v for k,v in config.items() if k != "centromeres"})
    add_sources(config,genomes,sources,gff_feature_types)
    if sources:
        merge_candidate_windows(config,genomes,catalog,flank)
    candidates, lengths = make_candidates(genomes,config,catalog,flank)
    if not candidates:
        raise ValueError("No native centromere candidates; supply --centromere-source")
    audit = add_repeats(candidates,lengths,repeat_root,repeat_sources)
    data = dict(schemaVersion=1,overviewHref=overview_name,
                complexHref=complex_name if (bundle/complex_name).is_file() else None,
                candidates=candidates,comparisons=make_comparisons(candidates,catalog),matrices=copy.deepcopy(matrices or []),
                positionAudits=copy.deepcopy(position_audits or []))
    for comparison in data["comparisons"]:
        comparison["orderedSummary"] = summarize_comparison(comparison)
    for position_audit in data["positionAudits"]:
        if lengths.get(position_audit["species"],{}).get(position_audit["chr"])!=position_audit["length"]:
            raise ValueError("Density audit chromosome/assembly length mismatch")
        match=next((c for c in candidates if c["tool"]=="trf-density" and c["species"]==position_audit["species"] and c["chr"]==position_audit["chr"] and position_audit.get("candidate") and c["start"]==position_audit["candidate"]["start"] and c["end"]==position_audit["candidate"]["end"]),None)
        if match:position_audit["candidateId"]=match["id"]
    ids = {c["id"]:c for c in candidates}
    for matrix in data["matrices"]:
        units = matrix.get("parameters", {}).get("identityUnits", "fraction")
        if units == "percent":
            for cell in matrix.get("cells", []):
                if cell.get("identity") is not None:
                    cell["identity"] /= 100
            matrix["parameters"] = dict(matrix["parameters"],identityUnits="fraction",inputIdentityUnits="percent",
                identityDefinition="Canonical matches / alignment columns in one selected local alignment")
        elif units != "fraction":
            raise ValueError(f"Unsupported identity units: {units}")
        validate_matrix_provenance(matrix, ids, lengths)
    if before != {k:v for k,v in config.items() if k != "centromeres"}:
        raise AssertionError("Layout configuration changed unexpectedly")
    # Local script loading works offline under file:// without embedding every repeat in the landing page.
    payloads = []
    for i,c in enumerate(candidates,1):
        c["repeatRecordCount"] = len(c["repeats"])
        c["detailFile"] = f"centromere_data/c{i:04d}.js"
        payload = {key:c.pop(key) for key in ("repeats","repeatSummary","tracks","periodicity")}
        payloads.append((c,payload))
    # Validate matrix units and cell bounds before moving large arrays to offline shards.
    render_detail(data)
    matrix_payloads = []
    for i,m in enumerate(data["matrices"],1):
        m["dataFile"] = f"centromere_data/m{i:04d}.js"
        matrix_payloads.append((m,dict(cells=m.pop("cells"))))
    html = render_detail(data)
    overview = _link_overview(page,config,span,"centromere.html")
    output.mkdir(parents=True)
    for item in bundle.iterdir():
        if item.is_file() and item.suffix in {".html",".tsv",".json"}:
            shutil.copyfile(item,output/item.name)
    (output/"centromere_data").mkdir()
    for c,payload in payloads:
        packed = dict(encoding="gzip-base64",payload=base64.b64encode(
            gzip.compress(_dump(payload).encode("utf-8"),mtime=0)).decode("ascii"))
        (output/c["detailFile"]).write_text("window.AutoKySCandidateData=window.AutoKySCandidateData||{};\n"
            + "window.AutoKySCandidateData["+_dump(c["id"])+"]="+_dump(packed)+";\n",encoding="utf-8")
    for m,payload in matrix_payloads:
        packed = dict(encoding="gzip-base64",payload=base64.b64encode(
            gzip.compress(_dump(payload).encode("utf-8"),mtime=0)).decode("ascii"))
        (output/m["dataFile"]).write_text("window.AutoKySMatrixData=window.AutoKySMatrixData||{};\n"
            + "window.AutoKySMatrixData["+_dump(m["id"])+"]="+_dump(packed)+";\n",encoding="utf-8")
    (output/overview_name).write_text(overview,encoding="utf-8")
    if sources and (output/complex_name).is_file():
        page = (output/complex_name).read_text(encoding="utf-8")
        _, slot = _slot(page,CATALOG_SLOT)
        page = _update(page,slot,catalog)
        page = render_imported_tracks(page)
        (output/complex_name).write_text(page,encoding="utf-8")
    (output/"centromere.html").write_text(html,encoding="utf-8")
    (output/"centromere_details.json").write_text(_dump(data),encoding="utf-8")
    (output/"centromere_import_audit.json").write_text(json.dumps(audit,indent=2),encoding="utf-8")
    with (output/"centromere_candidates.tsv").open("w",encoding="utf-8",newline="") as handle:
        fields = ("id","species","chr","start","end","tool","name","source","repeatRecordCount")
        writer = csv.DictWriter(handle,fieldnames=fields,delimiter="\t",extrasaction="ignore")
        writer.writeheader();writer.writerows(candidates)
    return data


def merge_candidate_windows(config,genomes,catalog,flank):
    by_species = {s["name"]:s for s in catalog.setdefault("species",[])}
    lengths = {g["label"]:{r["seq_id"]:r["length"] for r in g["records"]} for g in genomes}
    for r in config["centromeres"]["regions"]:
        if not r.get("inputFormat"):
            continue
        sp = genomes[r["row"]]["label"]
        if sp not in by_species:
            by_species[sp] = dict(name=sp,chroms=[])
            catalog["species"].append(by_species[sp])
        chroms = by_species[sp]["chroms"]
        chrom = next((c for c in chroms if c["id"]==r["chr"]),None)
        if chrom is None:
            chrom = dict(id=r["chr"],label=r["chr"],length=lengths[sp][r["chr"]],windows=[])
            chroms.append(chrom)
        w = next((w for w in chrom["windows"] if w["start"]<=r["start"]<r["end"]<=w["end"]),None)
        if w is None:
            w = dict(start=max(0,r["start"]-flank),end=min(chrom["length"],r["end"]+flank),annotationOnly=True)
            chrom["windows"].append(w)
        r["windowStart"] = w["start"]
        w.setdefault("importedTracks",[]).append(dict(name=r["importTool"]+" candidates",items=[
            dict(start=r["start"],end=r["end"],label=r["name"],source=r["inputFile"],color=r["markerColor"])]))
    legends = config["centromeres"].setdefault("importLegend",[])
    names = {x["label"] for x in legends}
    for r in config["centromeres"]["regions"]:
        tool = r.get("importTool")
        if r.get("inputFormat") and tool not in names:
            legends.append(dict(label=tool,color=r["markerColor"]))
            names.add(tool)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--bundle",type=Path,required=True)
    p.add_argument("--overview",default="dolphin.overview.html",help="Overview filename inside bundle")
    p.add_argument("--complex",default="dolphin.html",help="Complex filename inside bundle")
    p.add_argument("--centromere-tool",choices=("easycen","quartet","bed","trf-density"),
                   help="Multi-species candidate directory format; imports results, does not run the predictor")
    p.add_argument("--centromere-dir",type=Path,help="Result root organized by exact species labels")
    p.add_argument("--centromere-source",nargs=3,action="append",default=[],metavar=("FORMAT","SPECIES","PATH"),
                   help="Repeatable: easycen, quartet, trf-density, bed:TOOL or gff:TOOL, exact genome label, result path")
    p.add_argument("--repeat-root",type=Path)
    p.add_argument("--gff-feature-type", action="append", default=None,
                   help="Explicit GFF candidate feature type; repeat to override the centromere-only default")
    p.add_argument("--repeat-source",nargs=3,action="append",default=[],metavar=("SPECIES","NAME","PATH"))
    p.add_argument("--matrices",type=Path,help="JSON matrix list from centromere-similarity")
    p.add_argument("--position-audit",type=Path,help="Completed centromere-density output directory")
    p.add_argument("--flank",type=int,default=50_000)
    p.add_argument("-o","--output",type=Path,required=True)
    a = p.parse_args(argv)
    if a.flank < 0 or any(Path(n).name != n for n in (a.overview,a.complex)):
        p.error("flank must be nonnegative; overview and complex must be filenames")
    if bool(a.centromere_tool)!=bool(a.centromere_dir):
        p.error("--centromere-tool and --centromere-dir must be supplied together")
    try:
        if a.centromere_tool:
            _,genomes,_,_,_ = read_bundle(a.bundle,a.overview,a.complex)
            discovered = []
            table = a.centromere_dir/"all_species.centromeres.tsv"
            for g in genomes:
                files = ([a.centromere_dir/g["label"]/"candidates.bed"] if a.centromere_tool=="trf-density" and (a.centromere_dir/g["label"]/"candidates.bed").is_file() else
                         [] if a.centromere_tool=="trf-density" else
                         [table] if a.centromere_tool=="easycen" and table.is_file() else
                         candidate_files(a.centromere_tool,a.centromere_dir,g["label"]))
                for file in files:
                    if any(read_candidates("bed" if a.centromere_tool=="trf-density" else a.centromere_tool,file,g["label"])):
                        discovered.append((a.centromere_tool,g["label"],str(file)))
                if not files:
                    print(f"[centromere-details] no {a.centromere_tool} candidate file for {g['label']}",file=sys.stderr)
            if not discovered:
                raise ValueError("No candidate files found in --centromere-dir")
            a.centromere_source = discovered + a.centromere_source
        matrices = json.loads(a.matrices.read_text()) if a.matrices else None
        from .centromere_density import load_position_audits
        audits=load_position_audits(a.position_audit) if a.position_audit else None
        result = build_details(a.bundle,a.output,sources=a.centromere_source,repeat_root=a.repeat_root,
                               repeat_sources=a.repeat_source,matrices=matrices,flank=a.flank,
                               overview_name=a.overview,complex_name=a.complex,position_audits=audits,
                               gff_feature_types=a.gff_feature_type)
    except (OSError,ValueError,KeyError) as exc:
        p.exit(2,f"AutoKaryoScope centromere-details: {exc}\n")
    print(f"[centromere-details] {len(result['candidates'])} native candidates, "
          f"{len(result['comparisons'])} local-window comparisons: {a.output/a.overview}")


if __name__ == "__main__":
    main()
