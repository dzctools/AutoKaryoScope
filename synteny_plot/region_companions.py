"""Build coordinate-linked Complex region view and Centromere details companions."""
from collections import defaultdict
from urllib.parse import quote
import json
from pathlib import Path

from .centromere_detail_view import render_detail
from .centromere_details import _clipped, make_comparisons
from .centromere_ordered import summarize_comparison
from .complex_view import render_region_html
from .matrix_provenance import validate_matrix_provenance


def render_complex(catalog, overview_page, detail_page):
    template = (Path(__file__).parent/'assets/complex_focus.html').read_text(encoding="utf-8")
    if "frame" not in catalog:
        frame = render_region_html(dict(title="Complex region view",rows=[
            dict(id="region",label="Region",chrom="region",start=0,end=1)],tracks=[],links=[]))
        start, tail = frame.split('<script type="application/json" id="payload">',1)
        _, end = tail.split("</script>",1)
        catalog = dict(catalog,frame=[start+'<script type="application/json" id="payload">',"</script>"+end])
    payload = json.dumps(catalog,ensure_ascii=True,separators=(",",":"),allow_nan=False).replace("<","\\u003c")
    return template.replace("@@OVERVIEW@@",quote(overview_page)).replace(
        "@@DETAIL@@",quote(detail_page)).replace("@@CATALOG@@",payload)


def composition_track(region):
    """GC fraction in native bins, excluding ambiguous bases from the denominator."""
    bins = region.get("sequenceProfile",{}).get("bases",[])
    items = []
    for i,(a,c,g,t,other) in enumerate(bins):
        span = region["end"]-region["start"]
        n = a+c+g+t
        gc = (c+g)/n if n else None
        items.append(dict(start=region["start"]+i*span//len(bins),
                          end=region["start"]+(i+1)*span//len(bins),
                          color=("#%02x%02x%02x"%tuple(round(x+(y-x)*gc) for x,y in
                                zip((224,243,242),(20,96,105)))) if n else "#999999",
                          label=(f"GC {gc:.2%}" if n else "No called bases")+
                                f" | A {a}, C {c}, G {g}, T {t}, ambiguous {other}"))
    return dict(name="GC / called bases",items=items)


def build_catalog(genomes, blocks, turns, candidates, windows=None):
    windows = windows or {}
    indexed = defaultdict(list)
    for c in candidates:
        indexed[c["species"],c["chr"]].append(c)
    catalog = dict(species=[],context=[],originals=[],links=[],metrics=None,
                   initialTurns={g["label"]:sorted(t) for g,t in zip(genomes,turns)})
    for g in genomes:
        chroms = []
        for record in g["records"]:
            chrom = record["seq_id"]
            entries = indexed[g["label"],chrom]
            if not entries:
                continue
            rows = []
            for c in entries:
                window = dict(windows.get(c["id"],{}), **c["window"], candidateId=c["id"],
                              candidate=[c["start"],c["end"]])
                window.setdefault("importedTracks",c.get("tracks",[]))
                rows.append(window)
            chroms.append(dict(id=chrom,label=chrom,length=record["length"],windows=rows))
        if chroms:
            catalog["species"].append(dict(name=g["label"],chroms=chroms))
    for i,b in enumerate(blocks):
        pair = b["pair"]
        upper,lower = genomes[pair]["label"],genomes[pair+1]["label"]
        link=dict(us=b["upperStart"],ue=b["upperEnd"],ls=b["lowerStart"],le=b["lowerEnd"],strand=b["strand"],
                  evidence="paf",identity=b.get("identity"),mapq=b.get("mapq"),
                  source="Overview alignment "+str(b.get("alignmentId",i+1)),
                  source_line=b.get("pafLine",i+1))
        # A shared window can contain several candidates. Clip this source
        # alignment once per distinct pair of windows, never across PAF rows.
        clipped_windows = set()
        for u in indexed[upper,b["upper"]]:
            for v in indexed[lower,b["lower"]]:
                key = tuple(c["window"][k] for c in (u, v) for k in ("start", "end"))
                if key in clipped_windows:
                    continue
                clipped_windows.add(key)
                part=_clipped(link,u["window"],v["window"])
                if part:
                    catalog["links"].append(dict(part,upperSpecies=upper,lowerSpecies=lower,
                        upperChr=b["upper"],lowerChr=b["lower"],upperWindow=[u["window"]["start"],u["window"]["end"]],
                        lowerWindow=[v["window"]["start"],v["window"]["end"]]))
    return catalog


def write_companions(overview, layer, genomes, blocks, turns, matrices=()):
    """Write native companions for a new CLI plot with regional FASTA measurements."""
    detail=overview.with_suffix(".centromere.html")
    complex_page=overview.with_suffix(".regions.html")
    candidates=[]
    for r in layer["regions"]:
        track=composition_track(r)
        candidates.append(dict(id=r["id"],species=genomes[r["row"]]["label"],chr=r["chr"],
            start=r["start"],end=r["end"],window=dict(start=r["start"],end=r["end"]),
            name=r.get("name"),source=layer.get("source"),tool=r.get("importTool","supplied annotation"),
            stats=r.get("easycenStats",{}),tracks=[track] if track["items"] else [],
            notes=[r["selfMatrixNote"]] if r.get("selfMatrixNote") else [],
            repeats=[],sources=[],repeatSummary=[],periodicity=[]))
        r["detailId"]=r["id"]
    # Imported ModDotPlot matrices may cover a deliberately wider native
    # window than the annotated candidate.  Preserve the candidate interval,
    # but widen only its bundled display window so provenance validation and
    # the sequence heatmap can reach every reported matrix bin.
    native = {c["id"]: c for c in candidates}
    lengths = {g["label"]: {r["seq_id"]: r["length"] for r in g["records"]} for g in genomes}
    for matrix in matrices or ():
        validate_matrix_provenance(matrix, native, lengths, native_scope=True)
        for side in ("upper", "lower"):
            cid = matrix.get(side + "Id")
            c = next((x for x in candidates if x["id"] == cid), None)
            interval = matrix.get(side + "Window")
            if c is not None and isinstance(interval, list) and len(interval) == 2:
                c["window"]["start"] = min(c["window"]["start"], interval[0])
                c["window"]["end"] = max(c["window"]["end"], interval[1])
    catalog=build_catalog(genomes,blocks,turns,candidates)
    comparisons=make_comparisons(candidates,catalog)
    for c in comparisons:
        c["orderedSummary"]=summarize_comparison(c)
    data=dict(schemaVersion=1,overviewHref=overview.name,complexHref=complex_page.name,
              candidates=candidates,comparisons=comparisons,matrices=list(matrices))
    complex_page.write_text(render_complex(catalog,overview.name,detail.name),encoding="utf-8")
    detail.write_text(render_detail(data),encoding="utf-8")
    layer.update(detailPage=detail.name,complexPage=complex_page.name)
