"""Refresh a cached AutoKyS overview in place in memory, preserving custom gene layers."""
import json
import re

from .html_template import HTML_TEMPLATE


FLANK_OVERLAY = r'''
const CEN_FLANK = "#81a7c9";

function flankProjectionsInView(points, layouts, rowYByOriginal) {
  if (!document.getElementById("showCenFlanks").checked) return [];
  const result = [];
  for (const link of CEN.flankLinks || []) {
    const source = points.get(link.source);
    const target = link.target ? points.get(link.target) : null;
    const layout = layouts[link.targetRow];
    if (!source || (link.target && !target) || !layout ||
        !Object.prototype.hasOwnProperty.call(layout, link.targetChr)) continue;
    const a = mapX(layout, link.targetChr, link.projectedStart);
    const b = mapX(layout, link.targetChr, link.projectedEnd);
    const rowY = rowYByOriginal[link.targetRow];
    const useCandidateDot = target && !CEN.markersOnly;
    const x = useCandidateDot ? target.x : (a + b) / 2;
    const y = useCandidateDot ? target.y : rowY + Math.sign(source.y - rowY) * (CONFIG.barHeight / 2 + 6);
    result.push({link, source, target, a, b, x, y});
    source.flankCount = (source.flankCount || 0) + 1;
    if (target) target.flankCount = (target.flankCount || 0) + 1;
  }
  return result;
}

function flankLine(d) {
  const g = makeSvgEl("g", {fill: "none", "stroke-linecap": "round"});
  g.appendChild(makeSvgEl("path", {d, stroke: "white", "stroke-width": 6}));
  g.appendChild(makeSvgEl("path", {d, stroke: CEN_FLANK, "stroke-width": 3.4, "stroke-dasharray": "6 6"}));
  return g;
}

function drawCentromereFlanks(flanks, endpoints = false) {
  for (const {link, source, target, a, b, x, y} of flanks) {
    if (endpoints && target && !CEN.markersOnly) continue;
    const mark = endpoints
      ? makeSvgEl("g", {class: "centromere-flank-endpoint", "data-chr": link.targetChr})
      : flankLine(linkPath(source.x, source.y, x, y, false));
    if (endpoints) {
      const d = `M ${a} ${y-4} v 8 M ${a} ${y} H ${b} M ${b} ${y-4} v 8`;
      mark.appendChild(makeSvgEl("path", {d, stroke: "white", "stroke-width": 5, fill: "none"}));
      mark.appendChild(makeSvgEl("path", {d, stroke: CEN_FLANK, "stroke-width": 2.4, fill: "none"}));
      mark.appendChild(makeSvgEl("circle", {cx: x, cy: y, r: 4, fill: "white", stroke: CEN_FLANK, "stroke-width": 2}));
    } else {
      mark.setAttribute("class", "centromere-flank-link");
      mark.setAttribute("data-target-chr", link.targetChr);
    }
    mark.setAttribute("data-source", link.source);
    if (link.target) mark.setAttribute("data-target", link.target);
    bindCenTip(mark, ["Flank-supported position only; no direct candidate alignment for this pair",
      "Source: " + cenLocation(source.region),
      `Projected interval: ${GENOMES[link.targetRow].label} / ${link.targetChr}: [${fmtInt(link.projectedStart)}, ${fmtInt(link.projectedEnd)})`,
      target ? "Overlapping annotated candidate: " + cenLocation(target.region) : "Open endpoint: projected interval, not a candidate marker",
      `Left / right anchor: ${link.anchorBp.map(fmtInt).join(" / ")} bp (MAPQ ${link.anchorMapq.join(" / ")})`,
      `Placement strand: ${link.strand}; search flank: ${fmtInt(link.flankBp)} bp per side`]);
    svg.appendChild(mark);
  }
}
'''


def replace_once(page, old, new):
    if page.count(old)!=1:
        raise ValueError("Unexpected overview template near: "+old[:85])
    return page.replace(old,new,1)


def svg_data(v):
    return json.dumps(v,ensure_ascii=True,separators=(",",":")).replace("<","\\u003c")


def update_overview(page,regions,links,native,flanks,*,markers_only=False):
    keys=("GENOMES","BLOCKS","CONFIG","SV_EVENTS","INIT_TURNS")
    dec={key:re.compile(rf"^const {key} = (.+);$",re.M) for key in keys}
    data={key:json.loads(dec[key].search(page)[1]) for key in keys}
    config=data["CONFIG"]
    old_regions={(r["row"],r["chr"],r["start"],r["end"]):r for r in config["centromeres"]["regions"]}
    by_row={i:{r["seq_id"]:r["length"] for r in g["records"]} for i,g in enumerate(data["GENOMES"])}
    added=0
    for r in regions:
        row=int(r["row"])
        g=data["GENOMES"][row]
        length=native[(g["label"],r["chr"])]
        if not 0<=r["start"]<r["end"]<=length:
            raise ValueError("Centromere candidate outside sequence")
        if r["chr"] not in by_row[row]:
            records=g["records"]
            order=1+max((x.get("order",i) for i,x in enumerate(records)),default=-1)
            records.append(dict(seq_id=r["chr"],length=length,order=order,overviewOnly=True))
            by_row[row][r["chr"]]=length
            added+=1
        old=old_regions.get((row,r["chr"],r["start"],r["end"]))
        if old and old.get("easycenStats"):
            r["easycenStats"]=old["easycenStats"]
    blocks=data["BLOCKS"]
    orientation_source="saved initial orientation"
    if not any(data["INIT_TURNS"]) and any("svType" in b for b in blocks):
        # The cached five-species overview had no initial turns, but kept the original orientation evidence.
        from .cli import auto_turn_bottom_chromosomes_for_syn_orientation
        turns,_=auto_turn_bottom_chromosomes_for_syn_orientation(
            blocks,data["INIT_TURNS"],config.get("dominantChrPairKeys"),
            [g["label"] for g in data["GENOMES"]])
        data["INIT_TURNS"]=[sorted(t) for t in turns]
        orientation_source="replayed final_v3 display orientation from cached alignment evidence"
    for b in blocks:
        for k in ("svType","svDescription","svConfidence","svEventIds","LABEL"):
            b.pop(k,None)
    data["SV_EVENTS"]=[]
    config["showSvControls"]=False
    config["chromosomeOrder"]="synteny"
    config["centromeres"]={"regions":regions,"links":links,"flankLinks":flanks,"markersOnly":markers_only,
        "stats":{"labelsWithoutRegions":[]},"method":"paired bases in both native candidate intervals"}
    for k,r in dec.items():
        page,n=r.subn(lambda _:f"const {k} = {svg_data(data[k])};",page)
        if n!=1:
            raise ValueError(f"Unexpected duplicate {k} declarations")
    direct_control=('<label>Centromere links <select id="cenLinkScope"><option value="primary">Primary</option>'
                    '<option value="all">All supported</option><option value="none">Off</option></select></label> ')
    patches=(
      ('<label class="check"><input id="svColorMode" type="checkbox" aria-controls="svTypeControls"/> Color links by event type</label>',
       ''),
      ('<span id="svTypeControls" class="svControls"></span>',''),
      ('function setupSvControls() {','function setupSvControls() {\n  visibleSvTypes=new Set(["SYN"]); return;'),
      ('`SV: ${svType}${b.svDescription ? " - " + b.svDescription : ""}<br>` +',''),
      ('<option value="blocks">Genome blocks</option>','<option value="blocks" selected>Genome blocks</option>'),
      ('<option value="genes" selected>Gene synteny</option>','<option value="genes">Gene synteny</option>'),
      ('<label class="check"><input id="showCentromeres" type="checkbox" checked/> Candidate centromeres</label>',
       '<label class="check"><input id="showCentromeres" type="checkbox" checked/> Candidate centromeres</label> '
       +('' if markers_only else direct_control)
       +'<label class="check"><input id="showCenFlanks" type="checkbox" checked/> Flank projections</label>'),
      ('cenToggle.addEventListener("change", draw);',
       'cenToggle.addEventListener("change", draw);\n'
       'document.getElementById("cenLinkScope")?.addEventListener("change", draw);\n'
       'document.getElementById("showCenFlanks").addEventListener("change", draw);'),
      ('\nfunction parseChrList(',FLANK_OVERLAY+'\nfunction parseChrList('),
      ('  if (showCandidates) drawCentromereLinks(candidates.pairs);',
       '  candidates.flanks = showCandidates ? flankProjectionsInView(candidates.points, layouts, rowYByOriginal) : [];\n'
       '  if (showCandidates) drawCentromereFlanks(candidates.flanks);'),
      ('      drawCentromereMarkers(candidates.points);',
       '      drawCentromereFlanks(candidates.flanks, true);\n      drawCentromereMarkers(candidates.points);'),
      ('for (const link of CEN.links || []) {','for (const link of CEN.links || []) {\n'
       '    const mode=document.getElementById("cenLinkScope")?.value;\n'
       '    if(mode==="none"||(mode==="primary"&&!link.primary))continue;'),
      ('pairs.push({source, target, count: link.blockCount});','pairs.push({source,target,link,count:link.blockCount});'),
      ('for (const {source, target, count} of pairs) {','for (const {source, target, link} of pairs) {'),
      ('    line.setAttribute("data-target", target.region.id);',
       '    line.setAttribute("data-target", target.region.id);\n'
       '    line.setAttribute("data-primary",link.primary?"true":"false");\n'
       '    if(!link.primary)line.setAttribute("opacity",".45");'),
      ('bindCenTip(line, ["Block-supported centromere candidate pair (0-based, half-open)",\n'
       '      cenLocation(source.region), cenLocation(target.region), "Supporting blocks: " + fmtInt(count)]);',
       'bindCenTip(line, [link.primary?"Primary candidate correspondence":"Alternative candidate correspondence",\n'
       '      cenLocation(source.region), cenLocation(target.region),\n'
       '      "Paired bases in both candidate intervals (unique per side): "+fmtInt(link.sourceBp)+" / "+fmtInt(link.targetBp),\n'
       '      "Candidate coverage: "+(100*link.sourceFraction).toFixed(1)+"% / "+(100*link.targetFraction).toFixed(1)+"%"]);'),
      ('dot.addEventListener("click", event => showColorPicker(event, region.row, region.chr));',
       'dot.setAttribute("tabindex","0"); dot.setAttribute("role","link");\n'
       '    dot.setAttribute("aria-label","Open complex region: "+cenLocation(region)); dot.style.cursor="pointer";\n'
       '    const open=()=>location.assign("dolphin.html#"+new URLSearchParams({s:GENOMES[region.row].label,c:region.chr}));\n'
       '    dot.addEventListener("click",open); dot.addEventListener("keydown",e=>{if(e.key==="Enter"){e.preventDefault();open()}});'),
      ('"Pair support comes from the input blocks and is independent of the SV display filters."',
       '(CEN.markersOnly ? "Pale blue: flank-supported position only." : '
       '"Purple: paired bases inside both candidates. Pale blue: flank-supported position only."),\n'
       '    "An open endpoint marks a projected interval, not an annotated candidate centromere."'),
      ('"Counts refer to candidate annotations and block-supported pairs in this view."',
       '(CEN.markersOnly ? "Centromere position markers." : '
       '"Primary links are reciprocal best among pairs with at least 5 kb of uniquely covered bases on each side.")'),
      ('if (!support.length) lines.push("No block-supported pair in this view");',
       'if (!support.length) lines.push(CEN.markersOnly ? "No direct candidate alignment in this view" : "No displayed direct candidate alignment");\n'
       '    const flankCount = points.get(region.id).flankCount || 0;\n'
       '    if (flankCount) lines.push("Flank-only positions shown: " + fmtInt(flankCount));'),
      ('"Block-supported pairs: "','"Direct candidate alignments: "'),
      ('  if (view.pairs.length) {','  if (view.pairs.length && !CEN.markersOnly) {'),
      ('  svg.appendChild(g);\n  return y + 14;',
       '  if (document.getElementById("showCenFlanks").checked) {\n'
       '    y += 39;\n'
       '    if (!CEN.markersOnly) g.appendChild(flankLine("M 14 " + (y - 9) + " h 32"));\n'
       '    g.appendChild(makeSvgEl("circle", {cx: CEN.markersOnly ? 28 : 46, cy: y-9, r: 5, fill: "white", stroke: CEN_FLANK, "stroke-width": 2}));\n'
       '    g.appendChild(makeSvgEl("text", {x: 62, y, text: "Flank projections: " + fmtInt(view.flanks.length)}));\n'
       '  }\n  svg.appendChild(g);\n  return y + 14;'),
      ('lines.push("Supporting blocks: " + fmtInt(count) + " with " + cenLocation(peer));',
       'lines.push("Correspondence with " + cenLocation(peer));'),
    )
    for old,new in patches:
        page=replace_once(page,old,new)
    width_control=re.search(r'<label for="canvasWidthInput"[^>]*>.*?</label>',HTML_TEMPLATE,re.S)[0]
    old_width_control=re.search(r'<output id="canvasSizeInfo"[^>]*></output>',page)[0]
    page=replace_once(page,old_width_control,width_control)
    page=replace_once(page,'document.getElementById("canvasSizeInfo").textContent = `Canvas width: ${fmtInt(CONFIG.width)} px`;',
                      'canvasWidthInput.value = CONFIG.width;')
    old_resize=re.search(r'/\* ====== Drag-to-resize canvas ====== \*/.*?(?=function turnChromosome\()',page,re.S)[0]
    resize=re.search(r'/\* ====== Canvas width controls ====== \*/.*?(?=function turnChromosome\()',HTML_TEMPLATE,re.S)[0]
    page=replace_once(page,old_resize,resize)
    start,end="function buildSyntenyLayout(","function mapX("
    def snippet(text, anchor):
        a=text.index(anchor)
        return text[a:text.index(end,a)]
    page=replace_once(page,snippet(page,start),snippet(HTML_TEMPLATE,"function placementPairKey("))
    page=replace_once(page,"    const layout = buildSyntenyLayout(","    const layout = buildOverviewLayout(")
    a=HTML_TEMPLATE.index("  const hasExtraScaffolds =")
    column=HTML_TEMPLATE[a:HTML_TEMPLATE.index("  const layouts = [];",a)]
    layout_width="  const plotWidth = CONFIG.width - CONFIG.marginLeft - CONFIG.marginRight;\n"
    page=replace_once(page,layout_width,layout_width+column)
    page=replace_once(page,'svg.setAttribute("width", CONFIG.width);','svg.setAttribute("width", canvasWidth);')
    page=replace_once(page,'`0 0 ${CONFIG.width} ${canvasHeight}`','`0 0 ${canvasWidth} ${canvasHeight}`')
    control=re.search(r'<label>Chromosome order <select id="chromosomeOrder">.*?</select></label>',HTML_TEMPLATE,re.S)[0]
    page=replace_once(page,'<button onclick="resetFocus()">Reset view</button>',
                      '<button onclick="resetFocus()">Reset view</button>\n  '+control)
    setup=re.search(r'const chromosomeOrder = .*?chromosomeOrder.addEventListener\("change", draw\);',HTML_TEMPLATE,re.S)[0]
    page=replace_once(page,"setupSvControls();","setupSvControls();\n"+setup)
    return page,{"preserved_overview_blocks":len(blocks),"added_overview_scaffolds":added,"sv_events":0,
                 "initial_orientation_source":orientation_source,
                 "initial_turns":{g["label"]:t for g,t in zip(data["GENOMES"],data["INIT_TURNS"])}}
