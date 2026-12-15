"""Standalone atlas of local complex-region windows, not whole-chromosome synteny."""

import json
from html import escape


def render_atlas(data) -> str:
    """Render species/chroms/windows, periodicity tiles and source PAF links offline.

    Chromosome IDs are species-scoped. All coordinates are absolute, 0-based,
    half-open. PAF strips use linear interpolation within the supplied fragment's
    endpoints when clipping to both windows; they are not basewise CIGAR maps.
    Optional chromosome role is displayed verbatim. No files or URLs are loaded.
    """
    keys = set()
    names = set()
    for species in data["species"]:
        name = species["name"]
        if not isinstance(name, str) or name in names:
            raise ValueError(f"Expected a unique species name: {name!r}")
        names.add(name)
        for chrom in species["chroms"]:
            key = (name, chrom["id"])
            if key in keys:
                raise ValueError(f"Duplicate chromosome: {key!r}")
            keys.add(key)
            for w in chrom.get("windows", []):
                if not 0 <= w["start"] < w["end"] <= chrom["length"]:
                    raise ValueError(f"Invalid local window for {key!r}: {w['start']}, {w['end']}")
    for link in data["links"]:
        for side in ("upper", "lower"):
            if (link[side+"Species"], link[side+"Chr"]) not in keys:
                raise ValueError(f"Unknown {side} PAF endpoint: {link[side+'Species']}, {link[side+'Chr']}")
        if (not 0 <= link["us"] < link["ue"] or not 0 <= link["ls"] < link["le"]
                or link["strand"] not in ("+", "-")):
            raise ValueError("Expected positive PAF intervals and a '+' or '-' strand")
    payload = json.dumps(data, ensure_ascii=True, separators=(",", ":"), allow_nan=False)
    before, after = _PAGE.split("@@PAYLOAD@@")
    downloads = ('<nav aria-label="Alignment records"><a href="comparisons.tsv">Anchor audit (TSV)</a>'
                 ' · <a href="runs.tsv">Local alignments (TSV)</a></nav>') if data.get("anchor_report") else ""
    if data.get("combined_evidence"):
        downloads = '<a id="atlasOverview" href="dolphin.overview.html">Overview</a>' + downloads
    layers = ('<span class="evidence"><label><input type="checkbox" id="atlasPaf" checked> Previous PAF</label>'
              '<label><input type="checkbox" id="atlasAnchored" checked> 50 kb flank realignment</label></span>'
              if data.get("combined_evidence") else "")
    return before.replace("@@TITLE@@", escape(str(data.get("title", "Complex-region atlas")))).replace(
        "@@DOWNLOADS@@",downloads).replace("@@LAYERS@@",layers) + (
        payload.replace("<", "\\u003c") + after)


_PAGE = r"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>@@TITLE@@</title><style>
*{box-sizing:border-box}body{margin:0;color:#17252c;background:white;font:13px/1.4 Arial,Helvetica,sans-serif}
header{padding:8px 14px;background:#fafbfc;border-bottom:1px solid #dbe1e4;display:flex;gap:12px;align-items:baseline;flex-wrap:wrap}
h1{font-size:16px;margin:0;overflow-wrap:anywhere}.bar,footer,.actions{display:flex;align-items:center;gap:7px 13px;flex-wrap:wrap}
.bar,footer{padding:8px 14px;border-bottom:1px solid #dbe1e4}button,input[type=search],a.detail{font:inherit;
 color:inherit;border:1px solid #bcc8ce;background:#f8fafc;border-radius:4px;padding:4px 8px}
button,a.detail{cursor:pointer}button:hover,a.detail:hover{background:#edf2f5}button:disabled{opacity:.5}
label{display:inline-flex;align-items:center;gap:4px;cursor:pointer}#atlasSpecies{display:flex;flex-wrap:wrap;gap:6px 12px}
.evidence{display:inline-flex;flex-wrap:wrap;gap:5px 10px;padding-inline-start:10px;border-inline-start:1px solid #dbe1e4}
#atlasViewport{width:100%;overflow-x:auto;overscroll-behavior-x:contain}#atlasSvg{display:block;margin:auto}
footer{color:#41535a;border-top:1px solid #dbe1e4}dialog{color:inherit;max-width:96vw;max-height:85vh;
 border:1px solid #a6b4bb;border-radius:6px;padding:14px}dialog::backdrop{background:#15253355}
#atlasPicker{width:720px}#atlasPicker[open]{display:flex;flex-direction:column;gap:10px}h2{margin:0 0 5px;font-size:16px}
#atlasList{overflow:auto;min-height:40px;border-block:1px solid #dbe1e4}section{padding:8px 0;border-bottom:1px solid #edf0f2}
.speciesHead{font-weight:600}.only{font-size:11px;padding:1px 5px;background:white}.chrGrid{display:grid;
 grid-template-columns:repeat(auto-fill,minmax(min(150px,100%),1fr));gap:5px 10px;margin:6px 0 0 12px}
.chrGrid>div{display:flex;gap:4px;align-items:center;justify-content:space-between}.chrGrid label{overflow-wrap:anywhere}
#atlasInfo pre,#atlasTip{font:12px/1.45 Arial,sans-serif;white-space:pre-line;overflow-wrap:anywhere}
#atlasTip{position:fixed;z-index:3;background:white;border:1px solid #8d9da5;padding:6px 9px;max-width:min(440px,95vw);
 pointer-events:none}#atlasInfo{width:min(560px,94vw)}#atlasInfo nav{display:flex;flex-wrap:wrap;gap:6px;margin:6px 0 12px}
@media(max-width:600px){header,.bar,footer{padding:7px 9px}.bar{gap:6px}}
</style></head><body><header><b>AutoKaryoScope</b><h1>@@TITLE@@</h1>@@DOWNLOADS@@</header>
<div class="bar"><button id="atlasSelect">Species &amp; chromosomes…</button><span id="atlasSpecies"></span>
<button id="atlasNuclear" title="Molecule: Chromosome; role: assembled-molecule">Chromosomes only</button>
<button id="atlasRestore">Restore all</button><button id="atlasExport">Export SVG</button>@@LAYERS@@</div>
<div id="atlasViewport" tabindex="0"><svg xmlns="http://www.w3.org/2000/svg" id="atlasSvg" role="group" aria-label="Local-window atlas"></svg></div>
<footer><output id="atlasStatus" aria-live="polite"></output></footer><div id="atlasTip" hidden></div>
<dialog id="atlasPicker"><h2>Select local windows by chromosome</h2><div class="actions">
<input type="search" id="atlasSearch" placeholder="Species, chromosome, accession or role" aria-label="Search chromosomes" autofocus>
<button id="atlasAll">Select all</button><button id="atlasNone">Clear all</button></div>
<div id="atlasList"></div><div class="actions"><output id="atlasSelected"></output><button id="atlasCancel">Cancel</button>
<button id="atlasApply">Apply</button></div></dialog>
<dialog id="atlasInfo"><h2 id="atlasInfoTitle"></h2><pre id="atlasInfoText"></pre><nav id="atlasDetails"></nav>
<div class="actions"><button id="atlasFocus">Focus this window</button><button id="atlasClose">Close</button></div></dialog>
<script type="application/json" id="atlasData">@@PAYLOAD@@</script><script>
(()=>{
"use strict";
const $=id=>document.getElementById(id),svg=$("atlasSvg"),ns=svg.namespaceURI,D=JSON.parse($("atlasData").textContent);
const genomes=[],chroms=[],windows=[],index=new Map(),pieces=[];
// Match the fixed EasyCen S5 bin edges and RGB values, independent of selection.
const scores=["#ecf2f6","#d3e5ef","#b2d3e6","#8cbdd7","#5ba0c4","#2c7ba5","#0f4c73"],noScore="#aeabad";
const binLabels=["0 (reported)","(0, 0.50)","[0.50, 0.60)","[0.60, 0.70)","[0.70, 0.80)","[0.80, 0.90)","[0.90, 1.00]"];
const plus="#c2c2c2",minus="#e59037",candidate="#885486";
const ribbonInk=[[plus,"#999"],[minus,"#ce761e"],["#369b99","#1e7473"],["#9c75ae","#78518c"]];
const bucket=l=>(l.evidence==="anchored"?2:0)+Number(l.strand==="-");
const linkEnabled=l=>l.evidence==="anchored"?$("atlasAnchored")?.checked!==false:$("atlasPaf")?.checked!==false;
const windowEnabled=w=>!w||!w.anchorOnly||$("atlasAnchored")?.checked!==false;
const nf=n=>Number(n).toLocaleString("en-US"),range=(s,e)=>"["+nf(s)+", "+nf(e)+")";
const speciesName=s=>s.replace(/_/g," "),chrLabel=c=>String(c.raw.label??c.raw.id);
const role=c=>c.raw.role?String(c.raw.role):"";
const nuclear=c=>String(c.raw.molecule||"").toLowerCase()==="chromosome"&&role(c).toLowerCase()==="assembled-molecule";
const caption=c=>chrLabel(c)+(role(c)&&!nuclear(c)&&!/^nuclear$/i.test(role(c))?" · "+(c.raw.molecule||role(c)):"");
for(const s of D.species){
  const g={name:s.name,list:[],i:genomes.length},ids=new Map();genomes.push(g);index.set(s.name,ids);
  for(const raw of s.chroms){
    const c={raw,g,i:chroms.length,list:[]};chroms.push(c);g.list.push(c);ids.set(raw.id,c);
    const list=raw.windows||[];
    (list.length?list:[null]).forEach((w,j)=>{
      const v={w,c,j,i:windows.length,edges:[]};c.list.push(v);windows.push(v);
    });
  }
}
const bin=z=>!Number.isFinite(z)||z<0||z>1?-1:z===0?0:1+Number(z>=.5)+Number(z>=.6)+Number(z>=.7)+Number(z>=.8)+Number(z>=.9);
// Clip both sides with a shared record fraction, including reverse orientation.
D.links.forEach((l,id)=>{
  const up=index.get(l.upperSpecies).get(l.upperChr),down=index.get(l.lowerSpecies).get(l.lowerChr);
  const a=l.us,b=l.ue,rev=l.strand==="-",p=rev?l.le:l.ls,q=rev?l.ls:l.le;
  for(const u of up.list){if(!u.w||a>=u.w.end||b<=u.w.start)continue;
    if(l.upperWindow&&(u.w.start!==l.upperWindow[0]||u.w.end!==l.upperWindow[1]))continue;
    for(const v of down.list){if(!v.w||l.ls>=v.w.end||l.le<=v.w.start)continue;
      if(l.lowerWindow&&(v.w.start!==l.lowerWindow[0]||v.w.end!==l.lowerWindow[1]))continue;
      const v0=(v.w.start-p)/(q-p),v1=(v.w.end-p)/(q-p);
      const lo=Math.max(0,(u.w.start-a)/(b-a),Math.min(v0,v1)),hi=Math.min(1,(u.w.end-a)/(b-a),Math.max(v0,v1));
      if(lo>=hi)continue;
      const e={id,u,v,us:a+lo*(b-a),ue:a+hi*(b-a),ls:p+lo*(q-p),le:p+hi*(q-p)};
      pieces.push(e);u.edges.push(e);v.edges.push(e);
    }
  }
});
let selected=new Set(chroms.map(c=>c.i)),draft=new Set(),focus=null,current=null,visibleEdges=[],frame=0;
const node=(tag,text)=>{const n=document.createElement(tag);if(text!==undefined)n.textContent=text;return n};
function el(tag,attrs={},text=null,parent=svg){
  const e=document.createElementNS(ns,tag);for(const [k,v] of Object.entries(attrs))e.setAttribute(k,v);
  if(text!==null)e.textContent=text;parent.append(e);return e;
}
const txt=(x,y,s,attrs={},parent=svg)=>el("text",{x,y,"font-size":11,fill:"#243338",...attrs},s,parent);
function short(n,width){
  if(n.getComputedTextLength()<=width)return;
  const full=n.textContent;let l=0,r=full.length;
  while(l<r){const m=Math.ceil((l+r)/2);n.textContent=full.slice(0,m)+"…";if(n.getComputedTextLength()>width)r=m-1;else l=m}
  n.textContent=full.slice(0,l)+"…";el("title",{},full,n);
}
const R=x=>Math.round(x*100)/100, ease=t=>t*t*(3-2*t);
function cellName(v){return caption(v.c)+(v.w&&v.c.list.length>1?" · "+(v.j+1):"")}
function description(v){
  const c=v.c,w=v.w,text=[speciesName(c.g.name)+" · "+caption(c),"Sequence: "+c.raw.id+" ("+nf(c.raw.length)+" bp)"];
  if(c.raw.molecule||role(c))text.push("Molecule: "+(c.raw.molecule||"unknown")+" · role: "+(role(c)||"unknown"));
  if(!w)return text.concat("No supplied local window");
  text.push("Window: "+range(w.start,w.end)+" bp (0-based, half-open)");
  if(w.candidate)text.push("Candidate: "+range(...w.candidate));
  else text.push("No supplied candidate interval");
  for(const p of w.projections||[])text.push("Flank-projected interval: "+range(...p)+" (not a confirmed centromere)");
  if(w.anchorStatus)text.push(w.anchorStatus);
  const n=new Set(v.edges.map(e=>e.id)).size;
  text.push(nf((w.tiles||[]).length)+" supplied periodicity intervals");
  text.push(n?nf(n)+" supplied overlapping alignment fragments":w.pafAvailable===false?
    "PAF input marked unavailable":"0 overlapping alignment fragments in the supplied links (not evidence of biological absence)");
  return text;
}
function safeDetail(p){
  return typeof p==="string"&&/^(?:[\w\p{L}.-][\w\p{L}. -]*\/)*[\w\p{L}.-][\w\p{L}. -]*\.html?(?:#[\w.-]+)?$/iu.test(p)&&!p.split("/").includes("..");
}
function narrow(v){
  const keep=new Set([v.i]);for(const e of v.edges)if(linkEnabled(D.links[e.id]))keep.add((e.u===v?e.v:e.u).i);
  focus=keep;selected=new Set([...keep].map(i=>windows[i].c.i));draw();
}
function choose(v){
  current=v;$("atlasTip").hidden=true;
  const files=(v.w?.details||[]).filter(safeDetail);
  $("atlasInfoTitle").textContent=speciesName(v.c.g.name)+" · "+cellName(v);
  $("atlasInfoText").textContent=description(v).join("\n");
  const nav=$("atlasDetails");nav.replaceChildren();
  for(const p of new Set(files)){const a=node("a",p);a.className="detail";a.href=p;nav.append(a)}
  $("atlasFocus").textContent=v.w?"Focus window and PAF partners":"Focus chromosome";
  $("atlasInfo").showModal();
}
$("atlasClose").onclick=()=>$("atlasInfo").close();
$("atlasFocus").onclick=()=>{$("atlasInfo").close();if(current)narrow(current)};
function box(name,on){
  const l=node("label"),c=node("input");c.type="checkbox";c.onchange=()=>on(c.checked);
  l.append(c,node("span",name));return [l,c];
}
function put(set,items,on){for(const c of items){if(on)set.add(c.i);else set.delete(c.i)}}
function tri(input,g,set){const n=g.list.reduce((s,c)=>s+Number(set.has(c.i)),0);
  input.checked=n>0&&n===g.list.length;input.indeterminate=n>0&&n<g.list.length;input.disabled=!g.list.length;return n}
for(const g of genomes){
  const [l,b]=box(speciesName(g.name),on=>{put(selected,g.list,on);focus=null;draw()});
  b.dataset.species=g.name;g.quick=b;$("atlasSpecies").append(l);
}
function only(items){draft=new Set(items.map(c=>c.i));picker()}
function picker(){
  const root=$("atlasList"),terms=$("atlasSearch").value.trim().toLowerCase().split(/\s+/).filter(Boolean);
  root.replaceChildren();
  for(const g of genomes){
    const found=g.list.filter(c=>terms.every(t=>[g.name,speciesName(g.name),c.raw.id,caption(c),role(c),c.raw.molecule].join(" ").toLowerCase().includes(t)));
    if(!found.length)continue;
    const s=node("section"),[l,b]=box(speciesName(g.name),on=>{put(draft,g.list,on);picker()});
    b.dataset.species=g.name;l.className="speciesHead";const n=tri(b,g,draft);
    const just=node("button","Only species");just.className="only";just.onclick=()=>only(g.list);
    s.append(l,document.createTextNode(" "+n+" / "+g.list.length+" "),just);
    const grid=node("div");grid.className="chrGrid";s.append(grid);
    for(const c of found){
      const wrap=node("div"),[lab,input]=box(caption(c),on=>{
        put(draft,[c],on);picker();
      });
      input.checked=draft.has(c.i);input.dataset.species=g.name;input.dataset.chr=c.raw.id;
      lab.title=c.raw.id+" · "+(role(c)||"role not supplied");
      const button=node("button","Only");button.className="only";button.title="Only "+speciesName(g.name)+" / "+caption(c);
      button.onclick=()=>only([c]);wrap.append(lab,button);grid.append(wrap);
    }
    root.append(s);
  }
  if(!root.childElementCount)root.append(node("p","No matching chromosomes."));
  $("atlasSelected").value=draft.size+" / "+chroms.length+" selected";
}
$("atlasSelect").onclick=()=>{draft=new Set(selected);$("atlasSearch").value="";picker();$("atlasPicker").showModal()};
$("atlasAll").onclick=()=>{put(draft,chroms,true);picker()};
$("atlasNone").onclick=()=>{draft.clear();picker()};
$("atlasSearch").oninput=picker;$("atlasCancel").onclick=()=>$("atlasPicker").close();
$("atlasApply").onclick=()=>{selected=new Set(draft);focus=null;$("atlasPicker").close();draw()};
$("atlasRestore").onclick=()=>{selected=new Set(chroms.map(c=>c.i));focus=null;
  for(const id of ["atlasPaf","atlasAnchored"])if($(id))$(id).checked=true;
  draw();
};
for(const id of ["atlasPaf","atlasAnchored"])if($(id))$(id).onchange=()=>{focus=null;draw()};
$("atlasNuclear").onclick=()=>{
  selected=new Set(chroms.filter(nuclear).map(c=>c.i));focus=null;draw();
};
$("atlasNuclear").disabled=!chroms.some(nuclear);
const layerPath=(paths,attrs,parent=svg)=>{
  for(let i=0;i<paths.length;i+=384)el("path",{...attrs,d:paths.slice(i,i+384).join(""),"data-spans":Math.min(384,paths.length-i)},null,parent);
};
const X=(g,b)=>g.x+(b-g.v.w.start)*g.width/(g.v.w.end-g.v.w.start);
function shape(e,u,v){
  const x1=X(u,e.us),x2=X(u,e.ue),x3=X(v,e.ls),x4=X(v,e.le);
  const down=u.y<v.y,y1=u.y+(down?23:0),y2=v.y+(down?0:23),dy=y2-y1;
  const pos=(a,b,t)=>a+(b-a)*ease(t), y=t=>y1+t*dy;
  const pt=(a,b)=>R(a)+" "+R(b);
  const edge=(a,b,t,s)=>{
    const k=(s-t)/3,p=pos(a,b,t),q=pos(a,b,s);
    return "C"+pt(p+(b-a)*6*t*(1-t)*k,y(t+k))+" "+pt(q-(b-a)*6*s*(1-s)*k,y(s-k))+" "+pt(q,y(s));
  };
  const cuts=[0,1];
  if(x4<x3){const f=(x2-x1)/(x2-x1+x3-x4);cuts.splice(1,0,.5-Math.sin(Math.asin(1-2*f)/3))}
  let d="";
  for(let j=1;j<cuts.length;j++){
    const t=cuts[j-1],s=cuts[j],m=(s+t)/2,order=pos(x1,x3,m)<=pos(x2,x4,m);
    const [a,b,c,h]=order?[x1,x3,x2,x4]:[x2,x4,x1,x3];
    d+="M"+pt(pos(a,b,t),y(t))+"H"+R(pos(c,h,t))+edge(c,h,t,s)+"H"+R(pos(a,b,s))+edge(a,b,s,t)+"Z";
  }
  return {e,x1,x2,x3,x4,y1,y2,d};
}
let layout=new Map(), bands=[],shownRows=[];
function draw(){
  cancelAnimationFrame(frame);$("atlasTip").hidden=true;svg.replaceChildren();layout=new Map();visibleEdges=[];bands=[];
  for(const g of genomes)tri(g.quick,g,selected);
  const visible=genomes.map(g=>({g,list:g.list.filter(c=>selected.has(c.i))
    .flatMap(c=>c.list.filter(v=>windowEnabled(v.w)&&(!focus||focus.has(v.i))))}))
    .filter(r=>r.list.length);
  const metric=document.createElement("canvas").getContext("2d");
  metric.font="italic 13px Arial";
  const left=Math.ceil(Math.min(310,genomes.reduce((n,g)=>Math.max(n,metric.measureText(speciesName(g.name)).width+26),167)));
  const maxN=visible.reduce((n,r)=>Math.max(n,r.list.length),1),space=6,right=22;
  const width=Math.max(830,$("atlasViewport").clientWidth,left+right+(maxN-1)*space+maxN*30);
  svg.setAttribute("width",width);svg.setAttribute("font-family","Arial,Helvetica,sans-serif");
  el("title",{},D.title||"Complex-region atlas");const bg=el("rect",{width,fill:"white"});
  short(txt(14,23,D.title||"Complex-region atlas",{"font-size":16,"font-weight":600}),width-30);
  txt(14,43,"Local windows · independent bp axes within each row · absolute coordinates [start, end)");
  let keyX=14,keyY=64;
  function legend(c,s,style="box"){
    const n=txt(0,0,s),w=n.getComputedTextLength()+39;
    if(keyX+w>width-right){keyX=14;keyY+=18}
    n.setAttribute("x",keyX+20);n.setAttribute("y",keyY);
    if(style==="ring")el("circle",{cx:keyX+8,cy:keyY-4,r:3,stroke:c,fill:"white"});
    else el("rect",{x:keyX,y:keyY-10,width:15,height:8,fill:style==="empty"?"white":c,
      stroke:style==="empty"?"#888":"none","stroke-dasharray":style==="empty"?"2 1":"none"});
    keyX+=w;
  }
  const byDir=[[],[],[],[]],totals=new Set(),supported=new Set();
  visible.forEach(({list},row)=>{
    const widthEach=(width-left-right-(list.length-1)*space)/list.length;
    list.forEach((v,j)=>layout.set(v.i,{v,row,x:left+j*(widthEach+space),width:widthEach,y:row*116}));
  });
  let hasCandidate=false,hasScore=false,unscored=false;
  for(const g of layout.values()){
    const w=g.v.w;if(!w)continue;
    if(w.candidate&&Math.min(w.end,w.candidate[1])>Math.max(w.start,w.candidate[0]))hasCandidate=true;
    if((w.tiles||[]).some(([a,b,z])=>bin(z)>=0&&a<w.end&&b>w.start))hasScore=true;
    unscored=true;
  }
  const active=[];
  for(const e of pieces){
    if(!layout.has(e.u.i)||!layout.has(e.v.i)||!linkEnabled(D.links[e.id]))continue;
    active.push(e);totals.add(e.id);supported.add(e.u.i);supported.add(e.v.i);
  }
  const seenBucket=new Set(active.map(e=>bucket(D.links[e.id])));
  if(hasScore){
    const n=txt(keyX,keyY,"EasyCen periodicity:");keyX+=n.getComputedTextLength()+10;
    scores.forEach((c,k)=>legend(c,binLabels[k]));
  }
  if(unscored)legend(noScore,"No score");
  if(hasCandidate)legend(candidate,"Candidate interval");
  if($("atlasAnchored")?.checked!==false){
    if([...layout.values()].some(g=>g.v.w?.anchors?.length))legend("#147a6a","Flank anchor");
    if([...layout.values()].some(g=>g.v.w?.projections?.length))legend("#9b6e27","Projected interval");
  }
  const kinds=D.combined_evidence?["Previous PAF (+)","Previous PAF (−)","Flank realignment (+)","Flank realignment (−)"]:
    ["Forward PAF (+)","Reverse PAF (−)"];
  kinds.forEach((kind,i)=>{if(seenBucket.has(i))legend(ribbonInk[i][0],kind)});
  if([...layout.values()].some(g=>!g.v.w))legend("white","No window","empty");
  if([...layout.values()].some(g=>g.v.w&&!supported.has(g.v.i)))legend("#526773","No visible PAF","ring");
  const firstY=keyY+40;
  shownRows=visible.map((r,i)=>firstY+116*i);
  for(const g of layout.values())g.y+=firstY;
  for(const e of active){
    const u=layout.get(e.u.i),v=layout.get(e.v.i),b=shape(e,u,v);
    byDir[bucket(D.links[e.id])].push(b.d);visibleEdges.push(b);
    for(let i=Math.min(u.row,v.row);i<Math.max(u.row,v.row);i++)(bands[i]||=[]).push(b);
  }
  byDir.forEach((paths,i)=>layerPath(paths,{class:"atlas-link","data-strand":i%2?"-":"+",
    "data-evidence":i>=2?"anchored":"paf",fill:ribbonInk[i][0],
    "fill-opacity":i>=2?.75:i?.70:.52,stroke:ribbonInk[i][1],"stroke-opacity":.65,"stroke-width":.35}));
  for(const {g,list} of visible){
    const group=el("g",{class:"atlas-row","data-species":g.name});
    const y=layout.get(list[0].i).y;
    short(txt(9,y+13,speciesName(g.name),{"font-style":"italic","font-size":13},group),left-19);
    for(const v of list){
      const {x,width:w}=layout.get(v.i),win=v.w,state=!win?"no-window":supported.has(v.i)?"aligned":"no-visible-paf";
      const tile=el("g",{class:"atlas-window","data-index":v.i,"data-species":v.c.g.name,"data-chr":v.c.raw.id,
        "data-window-index":win?v.j:-1,"data-state":state,"data-role":role(v.c),tabindex:0,role:"button",
        "aria-label":speciesName(g.name)+" / "+cellName(v)+(win?" "+range(win.start,win.end):" · no window"),
        cursor:"pointer"},null,group);
      if(win){tile.dataset.start=win.start;tile.dataset.end=win.end}
      const label=w>218&&win?cellName(v)+"   "+range(win.start,win.end):cellName(v);
      short(txt(x+w/2,y-5,label,{"text-anchor":"middle","font-size":10,"paint-order":"stroke",stroke:"white","stroke-width":2},tile),w);
      el("rect",{x,y,width:w,height:17,fill:win?noScore:"white",stroke:win?"#a3adad":"#78868a",
        "stroke-width":.7,"stroke-dasharray":win?"none":"3 2"},null,tile);
      if(win){
        const runs=scores.map(()=>[]),scale=b=>X(layout.get(v.i),b);
        for(const [a,b,z] of win.tiles||[]){
          const k=bin(z),l=Math.max(win.start,a),r=Math.min(win.end,b);if(k<0||r<=l)continue;
          const group=runs[k],last=group[group.length-1];
          if(last&&l>=last[0]&&l<=last[1])last[1]=Math.max(last[1],r);else group.push([l,r]);
        }
        runs.forEach((ranges,k)=>layerPath(ranges.map(([a,b])=>{
          const l=R(scale(a)),r=R(scale(b));return "M"+l+" "+(y+.5)+"H"+r+"v16H"+l+"Z";
        }),{class:"atlas-periodicity","data-bin":k,fill:scores[k]},tile));
        const c=win.candidate;
        if(c){const a=Math.max(win.start,c[0]),b=Math.min(win.end,c[1]);
          if(b>a)el("rect",{class:"atlas-candidate","data-start":c[0],"data-end":c[1],x:scale(a),y:y+19,
            width:scale(b)-scale(a),height:4,fill:candidate},null,tile)}
        for(const [a,b] of ($("atlasAnchored")?.checked===false?[]:win.anchors||[]))el("rect",{class:"atlas-anchor",x:scale(a),y:y+13,
          width:scale(b)-scale(a),height:3,fill:"#147a6a"},null,tile);
        for(const [a,b] of ($("atlasAnchored")?.checked===false?[]:win.projections||[]))el("rect",{class:"atlas-projection",x:scale(a),y:y+19,
          width:scale(b)-scale(a),height:3,fill:"none",stroke:"#9b6e27","stroke-width":1,
          "stroke-dasharray":"2 1"},null,tile);
        if(!supported.has(v.i))el("circle",{class:"atlas-no-paf",cx:x+w-4,cy:y+4,r:2.4,stroke:"#526773",fill:"white"},null,tile);
      }
      el("rect",{x,y:y-15,width:w,height:40,fill:"transparent","pointer-events":"all"},null,tile);
      tile.onclick=()=>choose(v);tile.onkeydown=ev=>{if(ev.key==="Enter"||ev.key===" "){ev.preventDefault();choose(v)}};
    }
  }
  if(!visible.length)txt(width/2,firstY+25,"No chromosomes selected",{"text-anchor":"middle","font-size":15});
  const height=firstY+Math.max(0,visible.length-1)*116+53;bg.setAttribute("height",height);
  svg.setAttribute("height",height);svg.setAttribute("viewBox","0 0 "+width+" "+height);
  const winCount=[...layout.values()].filter(g=>g.v.w).length;
  const sources=new Set();
  for(const id of totals){const l=D.links[id];if(l.source!=null&&l.source_line!=null)sources.add(JSON.stringify([l.source,l.source_line]))}
  const supportedChroms=new Set([...supported].map(i=>windows[i].c));
  const nuclearSupported=[...supportedChroms].filter(nuclear).length;
  Object.assign(svg.dataset,{species:visible.length,chromosomes:selected.size,windows:winCount,links:totals.size,
    fragments:totals.size,sourceRecords:sources.size,spans:active.length,
    linkedChromosomes:supportedChroms.size,linkedNuclear:nuclearSupported});
  $("atlasStatus").textContent=visible.length+" / "+genomes.length+" species · "+selected.size+" / "+chroms.length+
    " chromosomes/sequences · "+nf(winCount)+" windows · "+nf(totals.size)+" alignment fragments / "+nf(active.length)+
    " visible ribbons · "+nf(sources.size)+" identified source records"+
    (D.combined_evidence?" · "+nf(supportedChroms.size)+" sequences with links ("+nf(nuclearSupported)+" nuclear chromosomes)":"");
}
function local(ev){
  const p=svg.createSVGPoint();p.x=ev.clientX;p.y=ev.clientY;return p.matrixTransform(svg.getScreenCTM().inverse());
}
function hitBands(p){
  const at=Math.floor((p.y-shownRows[0])/116),hits=[];
  for(const b of bands[at]||[]){
    const t=(p.y-b.y1)/(b.y2-b.y1);if(t<0||t>1)continue;const f=ease(t);
    const a=b.x1+f*(b.x3-b.x1),z=b.x2+f*(b.x4-b.x2);
    const pad=Math.hypot(1,6*t*(1-t)*Math.max(Math.abs(b.x3-b.x1),Math.abs(b.x4-b.x2))/Math.abs(b.y2-b.y1));
    if(p.x>=Math.min(a,z)-pad&&p.x<=Math.max(a,z)+pad)hits.push(b);
  }
  hits.sort((a,b)=>Number(D.links[b.e.id].strand==="-")-Number(D.links[a.e.id].strand==="-"));return hits;
}
function pafInfo(b){
  const l=D.links[b.e.id],ref=(s,c,a,z)=>speciesName(s)+" / "+c+" "+range(a,z);
  const kind=D.combined_evidence?(l.evidence==="anchored"?"50 kb flank realignment":"Previous PAF"):"Alignment fragment";
  return [kind+" #"+b.e.id+" · PAF strand "+l.strand,
    ref(l.upperSpecies,l.upperChr,l.us,l.ue),ref(l.lowerSpecies,l.lowerChr,l.ls,l.le),
    "Source: "+(l.source??"not reported")+(l.source_line==null?"":":"+l.source_line),
    "Window clipping uses PAF endpoint interpolation, not a basewise alignment."];
}
function tooltip(ev){
  const tip=$("atlasTip"),t=ev.target.closest(".atlas-window"),p=local(ev);
  let lines;
  if(t){
    const g=layout.get(+t.dataset.index),v=g.v,w=v.w;lines=description(v);
    if(w){
      const bp=Math.min(w.end-1,Math.max(w.start,w.start+Math.floor((p.x-g.x)*(w.end-w.start)/g.width)));
      lines.push("Position: "+nf(bp)+" bp");
      const measured=(w.tiles||[]).filter(([a,b,z])=>a<=bp&&bp<b&&bin(z)>=0);
      if(measured.length){
        const best=measured.reduce((m,i)=>i[2]>m[2]?i:m);
        lines.push("Periodicity: "+best[2]+" · "+range(best[0],best[1]));
        if(measured.length>1)lines.push(measured.length+" overlapping scores; highest shown");
      }else lines.push("No supplied periodicity score at this position");
      if(w.source)lines.push("Source: "+w.source);
      if(t.dataset.state==="no-visible-paf"&&v.edges.length)lines.push("PAF partners outside this selection");
    }
  }else{
    const hits=hitBands(p);if(!hits.length){tip.hidden=true;return}
    lines=pafInfo(hits[0]);if(hits.length>1)lines.push(hits.length+" overlapping visible spans");
  }
  tip.textContent=lines.join("\n");tip.hidden=false;
  tip.style.left=Math.max(2,Math.min(innerWidth-tip.offsetWidth-2,ev.clientX+12))+"px";
  tip.style.top=Math.max(2,Math.min(innerHeight-tip.offsetHeight-2,ev.clientY+12))+"px";
}
svg.onpointermove=ev=>{cancelAnimationFrame(frame);frame=requestAnimationFrame(()=>tooltip(ev))};
svg.onpointerleave=()=>{cancelAnimationFrame(frame);$("atlasTip").hidden=true};
svg.addEventListener("click",ev=>{
  if(ev.target.closest(".atlas-window"))return;
  const hits=hitBands(local(ev));if(!hits.length)return;
  current=null;$("atlasFocus").disabled=true;$("atlasTip").hidden=true;
  $("atlasInfoTitle").textContent="PAF evidence";
  $("atlasInfoText").textContent=hits.slice(0,12).map(b=>pafInfo(b).join("\n")).join("\n\n")+
    (hits.length>12?"\nShowing 12 of "+nf(hits.length)+" visible spans":"");
  $("atlasDetails").replaceChildren();$("atlasInfo").showModal();
});
$("atlasInfo").onclose=()=>{$("atlasFocus").disabled=false};
$("atlasExport").onclick=()=>{
  const clone=svg.cloneNode(true);clone.removeAttribute("id");const desc=document.createElementNS(ns,"desc");
  desc.textContent=$("atlasStatus").textContent+". Local window widths are independently scaled within each species. PAF endpoints are clipped linearly.";
  clone.prepend(desc);
  const url=URL.createObjectURL(new Blob([new XMLSerializer().serializeToString(clone)],{type:"image/svg+xml;charset=utf-8"}));
  const a=node("a");a.href=url;a.download="complex-region-atlas.svg";a.click();setTimeout(()=>URL.revokeObjectURL(url),1500);
};
let resize;window.addEventListener("resize",()=>{clearTimeout(resize);resize=setTimeout(draw,120)});
draw();
})();
</script></body></html>"""
