"""Add candidate and repeat tracks to an existing linked AutoKyS bundle."""
import argparse
import csv
import json
import re
import shutil
import sys
from collections import defaultdict
from pathlib import Path

from .annotation_inputs import (REPEATS, TOOLS, candidate_files, coverage, read_candidates,
                                repeat_path, repeat_runs)


def _dump(value):
    return json.dumps(value, ensure_ascii=True, separators=(",", ":")).replace("<", "\\u003c")


def _slot(page, pattern):
    matches = list(re.finditer(pattern, page, re.M))
    if len(matches) != 1:
        raise ValueError("Expected one supported AutoKyS HTML data slot: " + pattern)
    m = matches[0]
    return json.loads(m[1]), m.span(1)


def _update(page, span, value):
    a, b = span
    return page[:a] + _dump(value) + page[b:]


def _replace(page, old, new):
    if page.count(old) != 1:
        raise ValueError("Unsupported AutoKyS viewer near: " + old[:80])
    return page.replace(old, new, 1)


CATALOG_SLOT = r'<script type="application/json" id="(?:catalog|atlasData)">([^<]+)</script>'


def render_imported_tracks(page):
    """Use native hooks for the legacy complex viewer and current region atlas."""
    if 'id="atlasData"' in page:
        if 'class:"atlas-import"' in page:
            return page
        anchor = '        const c=win.candidate;'
        drawing = """        const imports=win.importedTracks||[];
        imports.forEach((track,t)=>{
          const h=12/imports.length;
          for(const item of track.items){
            const a=Math.max(win.start,item.start),b=Math.min(win.end,item.end);
            if(b<=a)continue;
            const rect=el("rect",{class:"atlas-import","data-start":item.start,"data-end":item.end,
              x:scale(a),y:y+1+t*h,width:scale(b)-scale(a),height:h,fill:item.color},null,tile);
            el("title",{},track.name+" "+range(item.start,item.end)+" "+item.label,rect);
          }
        });
"""
        page = _replace(page, anchor, drawing + anchor)
        label = '  else text.push("No supplied candidate interval");'
        return _replace(page, label, """  else if(!w.importedTracks?.length)text.push("No supplied candidate interval");
  for(const t of w.importedTracks||[]){
    text.push(t.name+" ("+t.items.length+")");
    for(const item of t.items.slice(0,10)) text.push(range(item.start,item.end)+" "+item.label);
    if(t.items.length>10)text.push("Showing the first 10 imported records in this description.");
  }""")
    if 'for(const t of w.importedTracks||[])' in page:
        return page
    anchor = '    const known=originalTracks.get(r.k),computed=context.get(r.k);'
    return _replace(page, anchor, '    for(const t of w.importedTracks||[])tracks.push({...t,row});\n' + anchor)


def annotate(bundle, output, sources, repeat_root, coarse, fine, flank):
    overview_path, complex_path = (bundle / f for f in ("dolphin.overview.html", "dolphin.html"))
    if output.resolve().is_relative_to(bundle.resolve()):
        raise ValueError("Choose a new output directory outside the source bundle")
    overview, complex_page = (p.read_text(encoding="utf-8") for p in (overview_path, complex_path))
    genomes, _ = _slot(overview, r"^const GENOMES = (.+);$")
    config, config_span = _slot(overview, r"^const CONFIG = (.+);$")
    catalog, catalog_span = _slot(complex_page, CATALOG_SLOT)
    if config.get("annotationImport"):
        raise ValueError("Use the original bundle and list all desired sources in one command")
    config["annotationImport"] = True
    species = {g["label"]: i for i,g in enumerate(genomes)}
    lengths = {g["label"]: {r["seq_id"]:r["length"] for r in g["records"]} for g in genomes}
    indexed = {(s["name"],c["id"]):c for s in catalog["species"] for c in s["chroms"]}
    catalog_species = {s["name"]:s for s in catalog["species"]}
    overlay = config.setdefault("centromeres", {})
    marks = overlay.setdefault("regions", [])
    previous = {(r["row"],r["chr"],r["start"],r["end"]):r for r in marks if not r.get("importTool")}
    seen = set()
    audit, candidates, density = [], [], defaultdict(dict)
    for tool, label, path in sources:
        if tool not in TOOLS or (label is not None and label not in species):
            raise ValueError(f"Unknown tool or exact genome label: {tool}, {label}")
        total = 0
        for sp in ([label] if label else species):
            table = path / "all_species.centromeres.tsv"
            files = ([table] if tool == "easycen" and label is None and table.is_file()
                     else candidate_files(tool, path, sp, label is not None))
            if not files:
                if label is not None:
                    raise ValueError(f"No {tool} candidate files for {sp}: {path}")
                audit.append([sp, tool, "", 0, 0, "missing"])
            for f in files:
                added = outside = 0
                for chrom, a, b, name, score in read_candidates(tool,f,sp):
                    length = lengths[sp].get(chrom)
                    if length is None:
                        outside += 1
                        continue
                    if not 0 <= a < b <= length:
                        raise ValueError(f"{f}: invalid {chrom}:{a}-{b} for {sp} ({length} bp)")
                    key = (tool, sp, chrom, a, b)
                    if key in seen:
                        continue
                    seen.add(key)
                    added += 1
                    row = species[sp]
                    text, color = TOOLS[tool]
                    item = dict(start=a,end=b,label=" | ".join(filter(None,(name,score))) or text,
                                source=f.name,color=color)
                    candidates.append([sp,chrom,a,b,tool,name,score,str(f)])
                    reg = previous.get((row,chrom,a,b)) if tool == "easycen" else None
                    if reg is None:
                        reg = dict(id=f"import:{len(candidates)}",row=row,chr=chrom,start=a,end=b)
                        marks.append(reg)
                    reg.update(name=f"{text}: {item['label']}", importTool=tool, markerColor=color, inputFile=f.name)
                    c = indexed.get((sp,chrom))
                    if c is None:
                        c = dict(id=chrom,label=chrom,length=length,windows=[])
                        catalog_species[sp]["chroms"].append(c)
                        indexed[sp,chrom] = c
                    if c["length"] != length:
                        raise ValueError(f"Assembly lengths differ between views for {sp}/{chrom}")
                    window = next((w for w in c["windows"] if w["start"]<=a<b<=w["end"]),None)
                    if window is None:
                        window = dict(start=max(0,a-flank),end=min(length,b+flank),annotationOnly=True)
                        c["windows"].append(window)
                    reg["windowStart"] = window["start"]
                    density[sp,chrom].setdefault(text, []).append(item)
                total += added
                audit.append([sp,tool,str(f),added,outside,"imported" if added else "no new match"])
        if not total:
            raise ValueError(f"No new exact sequence matches for {tool} from {path}; check species and assembly IDs")
    for (sp,chrom), tracks in density.items():
        for w in indexed[sp,chrom]["windows"]:
            for name, items in tracks.items():
                _add_window_track(w, name+" (imported candidates)",
                                  [i for i in items if i["start"]<w["end"] and i["end"]>w["start"]])

    feature = config.setdefault("featureTracks", [])
    if repeat_root is not None:
        repeat_matches = 0
        for sub, title, color, stem in REPEATS:
            groups = []
            for sp in species:
                f = repeat_path(repeat_root,sp,sub,stem)
                if f is None:
                    audit.append([sp,title,"",0,0,"missing merged output"])
                    continue
                print(f"[annotations] {sp}: reading {title} from {f.name}", file=sys.stderr, flush=True)
                runs, matched, outside = repeat_runs(f,lengths[sp])
                repeat_matches += matched
                audit.append([sp,title,str(f),matched,outside,"imported" if matched else "no assembly match"])
                for chrom, spans in runs.items():
                    bins = coverage(spans,0,lengths[sp][chrom],coarse)
                    items = [[a,b,f"{bp/(b-a):.1%} coverage ({bp:,} bp)"] for a,b,bp in bins]
                    groups.append(dict(row=species[sp],chr=chrom,items=items))
                    c = indexed.get((sp,chrom), {})
                    for w in c.get("windows", []):
                        items = [dict(start=a,end=b,label=f"{bp/(b-a):.1%} coverage ({bp:,} bp)",
                                      color=_shade(color,bp/(b-a)),source=f.name)
                                 for a,b,bp in coverage(spans,w["start"],w["end"],fine)]
                        _add_window_track(w,f"{title} coverage",items)
            if groups:
                feature.append(dict(type="repeat",name=f"{title} coverage ({coarse:,} bp bins)",
                                    color=color,groups=groups,skipped=0))
        if not repeat_matches:
            raise ValueError(f"No merged repeat annotations matched sequences from {repeat_root}")

    overlay["importLegend"] = [dict(label=TOOLS[t][0],color=TOOLS[t][1]) for t in TOOLS
                               if any(row[4]==t for row in candidates)]
    overview = _update(overview,config_span,config)
    overview = _replace(overview,'    dot.setAttribute("data-region-id", region.id);',
                        '    dot.setAttribute("data-region-id", region.id);\n'
                        '    if (region.markerColor) dot.setAttribute("fill", region.markerColor);')
    if "{s:GENOMES[region.row].label,c:region.chr}" in overview:
        overview = _replace(overview,'{s:GENOMES[region.row].label,c:region.chr}',
                            '{s:GENOMES[region.row].label,c:region.chr,...(region.windowStart == null ? {} : {w:region.windowStart})}')
    overview = _replace(overview,'  svg.appendChild(g);\n  return y + 14;','''  for (const source of CEN.importLegend || []) {
    y += 39;
    const dot = cenDot(28, y - 9, 10);
    dot.setAttribute("fill", source.color);
    g.appendChild(dot);
    g.appendChild(makeSvgEl("text", {x: 49, y, text: source.label + " candidates"}));
  }
  svg.appendChild(g);
  return y + 14;''')
    complex_page = _update(complex_page,catalog_span,catalog)
    complex_page = render_imported_tracks(complex_page)
    output.mkdir(parents=True,exist_ok=False)
    for p in bundle.iterdir():
        if p.is_file() and p.suffix in (".tsv", ".html") and p not in (overview_path,complex_path):
            shutil.copyfile(p,output/p.name)
    (output/overview_path.name).write_text(overview,encoding="utf-8")
    (output/complex_path.name).write_text(complex_page,encoding="utf-8")
    _table(output/"imported_centromeres.tsv",("species","chr","start0","end0","tool","candidate","score","source"),candidates)
    _table(output/"annotation_import.tsv",("species","track","file","matched","outside_plot","status"),audit)
    print(f"[annotations] {len(candidates)} imported candidates; {sum(t['type']=='repeat' for t in feature)} repeat tracks: {output}")


def _shade(color,fraction):
    return "#"+"".join(f"{round(255-(255-int(color[i:i+2],16))*(.13+.87*fraction)):02x}" for i in (1,3,5))


def _add_window_track(window,name,items):
    if items:
        window.setdefault("importedTracks",[]).append(dict(name=name,items=items))


def _table(path,head,rows):
    with path.open("x",encoding="utf-8",newline="") as handle:
        writer = csv.writer(handle,delimiter="\t",lineterminator="\n")
        writer.writerow(head)
        writer.writerows(rows)


def main(argv=None):
    p = argparse.ArgumentParser(prog="AutoKaryoScope annotate",description=__doc__)
    p.add_argument("--bundle",type=Path,required=True,help="Existing Overview + Complex HTML directory")
    p.add_argument("--centromere-tool",choices=TOOLS,help="Predictor used for the multi-species result directory")
    p.add_argument("--centromere-dir",type=Path,help="Result directory organized by exact species labels")
    p.add_argument("--centromere-source",nargs=3,action="append",default=[],metavar=("TOOL","SPECIES","FILE_OR_DIR"),
                   help="Optional repeatable import of an individual result")
    p.add_argument("--repeat-root",type=Path,help="Species directories containing known/repeatmasker, known/trf and denovo/repeatmasker")
    p.add_argument("--overview-bin",type=int,default=2_000_000)
    p.add_argument("--complex-bin",type=int,default=20_000)
    p.add_argument("--flank",type=int,default=50_000,help="Context around new unaligned candidate windows")
    p.add_argument("-o","--output",type=Path,required=True,help="New HTML bundle directory")
    a = p.parse_args(argv)
    if bool(a.centromere_tool)!=bool(a.centromere_dir) or not(a.centromere_tool or a.centromere_source or a.repeat_root):
        p.error("provide --centromere-tool and --centromere-dir together, --centromere-source, or --repeat-root")
    if min(a.overview_bin,a.complex_bin)<=0 or a.flank<0 or a.output.exists():
        p.error("bins must be positive, flank nonnegative, and the output directory new")
    if a.repeat_root is not None and not a.repeat_root.is_dir():
        p.error("repeat root does not exist")
    sources = [(t,s,Path(d)) for t,s,d in a.centromere_source]
    if a.centromere_tool:
        sources.insert(0,(a.centromere_tool,None,a.centromere_dir))
    try:
        annotate(a.bundle,a.output,sources,a.repeat_root,a.overview_bin,a.complex_bin,a.flank)
    except (OSError,ValueError,KeyError) as exc:
        p.exit(2,f"AutoKaryoScope annotate: {exc}\n")
