"""Accessible, offline region inspector for the synteny overview."""

MARKUP = """<dialog id="cenDetail" aria-labelledby="cenDetailTitle">
<form method="dialog"><button autofocus aria-label="Close centromere details">Close</button></form>
<h2 id="cenDetailTitle">Centromere region</h2><p id="cenLocus"></p><p id="cenSource"></p>
<p id="cenUnavailable" hidden>Sequence was not supplied for this interval.</p>
<div id="cenPlots" hidden>
<h3>Sequence composition</h3><div id="cenBaseKey"></div>
<svg id="cenBases" viewBox="0 0 560 96" role="img" aria-label="Base fractions in genomic order"></svg>
<div class="cenAxis"><span></span><span></span></div>
<h3>Within-region 4-mer similarity</h3>
<div class="cenMatrixRow"><svg id="cenMatrix" role="img" aria-label="Cosine similarity of window pairs"></svg>
<div><p id="cenScale"></p><p>Both axes follow native genomic order. Each cell compares the frequencies of overlapping 4-mers in two windows, combining reverse complements.</p><p>Gray = no valid 4-mers. Hover over a cell for its coordinates and score.</p></div></div>
</div><a id="cenAtlas" hidden>Open repeat annotations and detailed heatmaps &#8594;</a></dialog>"""

STYLE = """
#cenDetail {box-sizing:border-box;width:min(650px,94vw);max-height:88vh;overflow:auto;margin:auto;
  padding:22px 26px;border:1px solid #bcc8ca;border-radius:8px;color:#213335;background:white;font:14px/1.45 Arial,sans-serif}
#cenDetail::backdrop {background:#10252370}
#cenDetail form {float:right}
#cenDetail h2 {margin:0 70px 5px 0;font-size:20px}
#cenDetail h3 {margin:18px 0 6px;font-size:16px}
#cenDetail p {margin:4px 0 8px;overflow-wrap:anywhere}
#cenDetail [hidden] {display:none}
#cenBaseKey {display:flex;gap:4px 12px;flex-wrap:wrap;margin:8px 0}
#cenBaseKey i {display:inline-block;width:10px;height:10px;margin-right:4px}
#cenBases {width:100%;display:block}
.cenAxis,.cenMatrixRow {display:flex;justify-content:space-between;gap:12px}
.cenAxis {font-size:12px;color:#4b585a}
.cenMatrixRow {align-items:flex-start}
#cenMatrix {width:54%;max-width:275px;flex:none;aspect-ratio:1;shape-rendering:crispEdges}
#cenAtlas {display:block;margin-top:14px;color:#146858}
.centromere-marker {cursor:pointer}
.centromere-marker:focus-visible {stroke:#174ddb;stroke-width:4px}
"""

SCRIPT = r"""
function localCentromerePage(value) {
  return typeof value==="string" && /^(?:\.\.\/)*[\w. \u0080-\uffff-]+\.html$/i.test(value) ? value : null;
}
function openCentromere(region) {
  hideTip();
  const byId = id => document.getElementById(id);
  const sequence = region.sequenceProfile;
  byId("cenLocus").textContent = cenLocation(region) + " · 0-based, half-open · " + fmtInt(region.end - region.start) + " bp";
  byId("cenSource").textContent = [CEN.label, region.name].filter(Boolean).join(" · ");
  byId("cenUnavailable").hidden = !!sequence;
  byId("cenPlots").hidden = !sequence;
  const atlas = byId("cenAtlas");
  const hasAtlas = typeof CEN.detailPage === "string" && /^(?:\.\.\/)*[a-zA-Z0-9_-]+\.html$/.test(CEN.detailPage);
  atlas.hidden = !hasAtlas;
  if (hasAtlas) {
    atlas.href = CEN.detailPage + "#" + new URLSearchParams({
      s: GENOMES[region.row].label, c: region.chr, a:region.start, b:region.end
    });
  } else atlas.removeAttribute("href");
  if (sequence) {
    const bases = sequence.bases, n = bases.length;
    const bounds = i => region.start + Math.floor(i*(region.end-region.start)/n);
    const windowLabel = i => "[" + fmtInt(bounds(i)) + ", " + fmtInt(bounds(i+1)) + ")";
    const names = ["A","C","G","T","Ambiguous"], colors = ["#147b70","#4578ac","#d39224","#a85876","#c2c6ca"];
    const basePlot = byId("cenBases"), key = byId("cenBaseKey");
    key.replaceChildren(); basePlot.replaceChildren();
    for (const [j, name] of names.entries()) {
      const count = bases.reduce((total,bin)=>total+bin[j],0);
      const label = document.createElement("span"), swatch = document.createElement("i");
      swatch.style.backgroundColor = colors[j];
      label.append(swatch, name+" "+(100*count/(region.end-region.start)).toFixed(1)+"%");
      key.appendChild(label);
    }
    function cell(plot, attrs, tip) {
      const rect = makeSvgEl("rect",attrs);
      rect.appendChild(makeSvgEl("title",{text:tip}));
      plot.appendChild(rect);
    }
    for (const [i, bin] of bases.entries()) {
      let y = 96;
      for (const [j,count] of bin.entries()) {
        if (!count) continue;
        const h = 96*count/(bounds(i+1)-bounds(i)); y-=h;
        cell(basePlot,{x:560*i/n,y,width:560/n,height:h,fill:colors[j]},
          windowLabel(i)+" · "+names[j]+" "+fmtInt(count)+" bp");
      }
    }
    const axis = byId("cenDetail").querySelectorAll(".cenAxis span");
    axis[0].textContent = fmtInt(region.start)+" bp"; axis[1].textContent = fmtInt(region.end)+" bp";
    const plot = byId("cenMatrix");
    plot.replaceChildren(); plot.setAttribute("viewBox","0 0 "+n+" "+n);
    const values = sequence.similarity.filter(v=>v!==null);
    const low = values.length ? Math.min(...values) : 0;
    byId("cenScale").textContent = values.length ? "Cosine similarity: "+low.toFixed(4)+" – 1.0000 (light to dark)."
      : "No windows contain a valid 4-mer.";
    for (let i=0;i<n;i++) for (let j=0;j<n;j++) {
      const hi=Math.max(i,j), lo=Math.min(i,j);
      const v=sequence.similarity[hi*(hi+1)/2+lo];
      const t=low===1 ? 1 : (v-low)/(1-low);
      const color=v===null ? "#bfc3c8" : "hsl(192 52% "+(96-72*t)+"%)";
      cell(plot,{x:i,y:j,width:1,height:1,fill:color},windowLabel(i)+" × "+windowLabel(j)+" · "+
        (v===null ? "no valid 4-mers" : v.toFixed(4)));
    }
  }
  byId("cenDetail").showModal();
}

function bindCentromereDetail(dot, region) {
  const detail = localCentromerePage(CEN.detailPage);
  dot.setAttribute("role",detail ? "link" : "button");
  dot.setAttribute("tabindex","0");
  if (!detail) dot.setAttribute("aria-haspopup","dialog");
  dot.setAttribute("aria-label","Open centromere details: "+cenLocation(region));
  const open = event => {
    event.preventDefault(); event.stopPropagation();
    if (detail) {
      const params = new URLSearchParams({s:GENOMES[region.row].label,c:region.chr,a:region.start,b:region.end});
      if (region.detailId) params.set("id",region.detailId);
      location.assign(detail+"#"+params);
    } else openCentromere(region);
  };
  dot.addEventListener("click",open);
  dot.addEventListener("keydown",event=>{if(event.key==="Enter" || event.key===" ") open(event);});
}
"""
