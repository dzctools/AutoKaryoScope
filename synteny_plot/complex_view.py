"""Self-contained, shared-bp-scale viewer for bounded genomic intervals."""

import json
import re
from html import escape


def _overview_link(path):
    if path is None:
        return ""
    # No origin, schemes, traversal, percent decoding, queries or file URLs.
    path = str(path)
    if (not re.fullmatch(r"(?:[\w.-][\w. -]*/)*[\w.-][\w. -]*\.html?(?:#[\w.-]+)?", path, re.I)
            or ".." in path.split("/")):
        return ""
    return '<a class="back" href="{}">Overview</a>'.format(escape(path, quote=True))


def render_region_html(data, overview_href=None) -> str:
    """Return an offline HTML figure. IDs are exact strings, coordinates absolute BED.

    Rows are in display order. Links join adjacent rows; PAF intervals have
    positive length. A supplied event may use a zero-width breakpoint on one
    side. Intervals extending outside a row are clipped in the drawing only.
    """
    lengths = {}
    limit = 2**53 - 1

    def interval(record, a, b, point=False):
        x, y = record[a], record[b]
        if not (type(x) is int and type(y) is int and 0 <= x <= y <= limit and (point or x < y)):
            raise ValueError(f"Invalid 0-based half-open interval: {a}={x}, {b}={y}")

    for i, row in enumerate(data["rows"]):
        key = row["id"]
        if not isinstance(key, str) or not key or key in lengths:
            raise ValueError(f"Expected unique, non-empty string row id: {key!r}")
        lengths[key] = i
        interval(row, "start", "end")
    if not lengths:
        raise ValueError("At least one region row is required")
    for link in data["links"]:
        u, l = link["upper"], link["lower"]
        if u not in lengths or l not in lengths or abs(lengths[u] - lengths[l]) != 1:
            raise ValueError(f"Expected adjacent region row IDs, got {u!r}, {l!r}")
        event = link["kind"] != "alignment"
        interval(link, "us", "ue", event)
        interval(link, "ls", "le", event)
        if not event and link["strand"] not in ("+", "-"):
            raise ValueError("PAF alignment strand must be '+' or '-'")
        identity = link.get("identity")
        if identity is not None and not (type(identity) in (float, int) and 0 <= identity <= 1):
            raise ValueError("Identity must be null or a fraction in [0, 1]")
    for track in data.get("tracks", []):
        if track["row"] not in lengths:
            raise ValueError(f"Unknown annotation row: {track['row']!r}")
        for item in track["items"]:
            interval(item, "start", "end")

    raw = json.dumps(data, ensure_ascii=True, allow_nan=False, separators=(",", ":")).replace("<", "\\u003c")
    slots = {"@@TITLE@@": escape(str(data["title"])), "@@BACK@@": _overview_link(overview_href),
             "@@DATA@@": raw}
    return re.sub(r"@@(?:TITLE|BACK|DATA)@@", lambda m: slots[m[0]], _PAGE)


_PAGE = r"""<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>@@TITLE@@</title><style>
*{box-sizing:border-box}body{margin:0;background:white;color:#111827;font:13px/1.45 Arial,Helvetica,sans-serif}
header,main{margin:auto}header{border-bottom:1px solid #e5e7eb}
h1{margin:0;overflow-wrap:anywhere}.back{color:#15655b}
.tools,#layers,.inspection{display:flex;align-items:center;gap:10px 16px;flex-wrap:wrap}
.tools{padding-bottom:10px}.tools label,#layers label{display:inline-flex;align-items:center;gap:5px}
button,select,input{font:inherit;color:inherit}button,select,input[type=number]{background:white;border:1px solid #b8c3c5;border-radius:4px;padding:3px 7px}
button{cursor:pointer}button:disabled{opacity:.45;cursor:default}input[type=number]{width:4.5em}
#layers{font-size:13px;margin:2px 0 12px}#layers i{width:12px;height:4px;display:inline-block}
#viewport{border-block:1px solid #b7c3c4;overflow-x:auto;max-width:100%;overscroll-behavior-x:contain}
svg{display:block;font-family:Arial,Helvetica,sans-serif}svg text{user-select:none}
.inspection{align-items:flex-start;padding:10px 0}pre{margin:4px 0;white-space:pre-wrap;overflow-wrap:anywhere;font:13px/1.5 ui-monospace,monospace}
#detail{flex:1 1 330px}#count{font-variant-numeric:tabular-nums}.fine{color:#526369;font-size:13px}
#tip{position:fixed;z-index:2;pointer-events:none;background:#fff;color:#24383c;border:1px solid #899c9e;
  padding:6px 9px;max-width:min(420px,90vw);font-size:12px;white-space:pre-line;overflow-wrap:anywhere}
details{border-top:1px solid #dce3e4;padding:8px 0}summary{cursor:pointer}
header{max-width:none;padding:7px 14px;background:#fafbfc;display:flex;gap:14px;align-items:baseline}
header strong{font:700 14px Arial;color:#253541}h1{font:400 14px Arial;color:#425059}.back{order:3;margin-left:auto}
main{max-width:none;padding:0}.toolbar{position:sticky;top:0;z-index:2;background:rgba(255,255,255,.96);
  box-shadow:0 2px 8px rgba(0,0,0,.035);border-bottom:1px solid #e5e7eb;padding:8px 14px;
  font:13px Arial,sans-serif}.tools{gap:5px 12px;padding:0}.toolbar button,.toolbar select,.toolbar input[type=number]{
  font:13px Arial,sans-serif;border-color:#cbd5df;border-radius:5px;padding:4px 7px}.toolbar button{background:#f8fafc}
.toolbar details{border:0;padding:4px 0 0}.toolbar summary{font-size:12px;color:#48565b}
#viewport{border:0;padding:8px 0}#plot{margin:auto}.inspection,main>details{padding:8px 14px;border-top:1px solid #e4e8e9}
#fullKey{max-width:min(90vw,520px);max-height:75vh;overflow:auto;border:1px solid #9ca3af;padding:13px}
#fullKey p{margin:3px 0}#fullKey i{display:inline-block;width:12px;height:10px;margin-right:6px;border:1px solid #777}
@media(max-width:650px){header{padding:6px 9px}.tools{gap:5px 8px}}
</style></head><body><header><strong>AutoKaryoScope</strong>@@BACK@@<h1>@@TITLE@@</h1></header><main>
<div class="toolbar"><div class="tools">
<label>View <select id="layoutMode"><option value="compact">Compact figure</option><option value="detail">Detailed coordinates</option></select></label>
<label>Main track <select id="primary"><option value="">Auto</option><option value="none">Region only</option></select></label>
<label>Alignment color <select id="mode"><option value="strand">PAF strand</option><option value="identity">Whole PAF record identity</option></select></label>
<label>Min PAF MAPQ <input type="number" id="mq" value="0" min="0" max="254"></label>
<label>PAF strand <select id="strand"><option value="">Both</option><option>+</option><option>-</option></select></label>
<label><input type="checkbox" id="ambOnly">Multiple placements only (PAF)</label>
<label>Row <select id="row"></select></label><button id="flip">Flip row</button>
<span><button id="minus" aria-label="Zoom out">−</button> <output id="zoom"></output> <button id="plus" aria-label="Zoom in">+</button></span>
<span><button id="left" aria-label="Pan left">←</button> <button id="right" aria-label="Pan right">→</button></span>
<button id="reset">Reset view</button><button id="export">Export SVG</button></div>
<details><summary>Evidence layers</summary><div id="layers" aria-label="Evidence layers"></div>
<button id="openKey">Full annotation key</button></details></div>
<dialog id="fullKey"><strong>Annotation key</strong>
<label>Filter <input id="keyFilter" type="search"></label> <button id="closeKey">Close</button>
<div id="keyItems"></div><button id="keyPrev">Previous</button> <button id="keyNext">Next</button> <output id="keyPage"></output></dialog>
<div id="viewport" tabindex="0" aria-label="Scrollable region figure"><svg id="plot" role="img" aria-label="Aligned region intervals and external evidence" xmlns="http://www.w3.org/2000/svg"></svg></div>
<div class="inspection"><div><strong>Record inspector</strong><div class="fine" id="count"></div>
<button id="prev" aria-label="Previous record">←</button> <button id="next" aria-label="Next record">→</button>
<button id="clear">Unpin</button></div><pre id="detail" aria-live="polite"></pre></div>
<details><summary>Input summary</summary><pre id="stats"></pre></details></main><div id="tip" hidden></div>
<script type="application/json" id="payload">@@DATA@@</script><script>
"use strict";
const D=JSON.parse(document.getElementById("payload").textContent), $=id=>document.getElementById(id);
const svg=$("plot"), vp=$("viewport"), ns="http://www.w3.org/2000/svg";
const rows=new Map(D.rows.map(r=>[r.id,r])),
  initialTurns=D.rows.filter(r=>r.initialReversed&&!r.missing).map(r=>r.id),
  flipped=new Set(initialTurns), tracks=D.tracks||[];
const kinds=[...new Set(D.links.map(l=>l.kind))], enabled=new Set(kinds), activeTracks=new Set(tracks.keys());
const eventColors=new Map(Object.entries({forward:"#bcbcbc",syntenic:"#bcbcbc",inversion:"#ee8719",duplication:"#43a5d5",
  inverted_duplication:"#efbe16",deletion:"#c4252e"}));
const idBins=[[0,"#c9d8e0","<80%"],[.8,"#94bfd0","80–<90%"],[.9,"#559bb4","90–<95%"],
  [.95,"#276e94","95–<99%"],[.99,"#123f65","99–100%"]];
const missing="#878b90", forward="#d6d6d6", reverse="#ee8a25", ambColor="#765c33";
const anchorForward="#369b99",anchorReverse="#9c75ae";
const nf=n=>Number(n).toLocaleString("en-US"), fmt=(a,b)=>"["+nf(a)+", "+nf(b)+")";
const info=v=>v==null?"not reported":typeof v==="object"?JSON.stringify(v):String(v);
const region=(id,s,e)=>{const r=rows.get(id);return r.label+" · "+r.chrom+" "+fmt(s,e)};
const eventColor=k=>eventColors.get(k)||"#65538a";
const bedColor=c=>/^#(?:[a-f0-9]{3}|[a-f0-9]{6})$/i.test(c)?c:"#50776e";
const nativeColors={INV:"#dc2626",INV_LIKE:"#007c91",INS:"#16a34a",DEL:"#f59e0b"};
if(D.links.some(l=>l.nativeSvType)){
  const select=$("mode");
  select.add(new Option("AutoKyS SV support","native"));
  select.value="native";
}
function color(l){
  if(l.kind!=="alignment") return eventColor(l.kind);
  if($("mode").value==="native")return nativeColors[l.nativeSvType] || forward;
  if($("mode").value==="strand"){
    if(D.combined_evidence&&l.evidence==="anchored")return l.strand==="+"?anchorForward:anchorReverse;
    return l.strand==="+"?forward:reverse;
  }
  if(l.identity==null)return missing;
  return idBins.reduce((c,b)=>l.identity>=b[0]?b[1]:c,missing);
}
function el(tag,attrs={},text=null,parent=svg){
  const n=document.createElementNS(ns,tag);for(const [k,v] of Object.entries(attrs))n.setAttribute(k,v);
  if(text!==null)n.textContent=text;parent.appendChild(n);return n;
}
function label(x,y,text,size=12,attrs={}){return el("text",{x,y,"font-size":size,fill:"#263c43",...attrs},text)}
function fitted(x,y,s,max,size=12){
  const n=label(x,y,s,size);
  if(n.getComputedTextLength()>max){n.setAttribute("textLength",max);n.setAttribute("lengthAdjust","spacingAndGlyphs")}
  return n;
}
function control(caption,checked,action,swatch){
  const wrap=document.createElement("label"), box=document.createElement("input");box.type="checkbox";box.checked=checked;
  box.onchange=()=>{action(box.checked);draw()};wrap.append(box);
  if(swatch){const s=document.createElement("i");s.style.background=swatch;wrap.append(s)}
  wrap.append(document.createTextNode(caption));$("layers").append(wrap);
}
for(const k of kinds)control(k==="alignment"?"PAF alignments":"External: "+k,true,
  on=>on?enabled.add(k):enabled.delete(k),k==="alignment"?null:eventColor(k));
tracks.forEach((t,i)=>control(rows.get(t.row).label+" · "+t.name,true,on=>on?activeTracks.add(i):activeTracks.delete(i)));
for(const r of D.rows)if(!r.missing)$("row").add(new Option(r.label+" · "+r.chrom,r.id));
for(const name of new Set(tracks.map(t=>t.name)))$("primary").add(new Option(name,"track:"+name));
$("stats").textContent=JSON.stringify(D.stats||{},null,2);
let zoom=1,ges=new Map(),records=[],hits=[],choice=0,pinned=false,highlight=null,frame=0,renderedWidth;
let px=1,base=0,full=0;
const measure=document.createElement("canvas").getContext("2d");measure.font="12px Arial";
const gutter=Math.min(222,Math.ceil(D.rows.reduce((m,r)=>Math.max(m,measure.measureText(r.label).width),55))+24);
const maxSpan=D.rows.reduce((m,r)=>Math.max(m,r.end-r.start),1);
const X=(r,bp)=>gutter+(flipped.has(r.id)?r.end-bp:bp-r.start)*px;
const tickStep=target=>{const n=10**Math.floor(Math.log10(Math.max(1,target)));
  return ([1,2,5,10].find(v=>v*n>=target)||10)*n};
const R=v=>Math.round(v*1000)/1000;
const smooth=t=>t*t*(3-2*t), slope=t=>6*t*(1-t);

// Intersect both row windows on the SAME fractional ribbon axis. Independent
// clamps would attach a clipped alignment to the wrong interval on its partner.
function ribbon(l){
  const a=rows.get(l.upper), b=rows.get(l.lower), neg=l.strand==="-";
  const v=neg?l.le:l.ls, w=neg?l.ls:l.le;
  let lo=0,hi=1;
  for(const [r,p,q] of [[a,l.us,l.ue],[b,v,w]]){
    if(p===q){if(p<r.start||p>r.end)return null;continue}
    const i=(r.start-p)/(q-p), j=(r.end-p)/(q-p);
    lo=Math.max(lo,Math.min(i,j));hi=Math.min(hi,Math.max(i,j));
  }
  if(hi<=lo)return null;
  const ga=ges.get(a.id),gb=ges.get(b.id),down=ga.y<gb.y;
  const x1=X(a,l.us+lo*(l.ue-l.us)),x2=X(a,l.us+hi*(l.ue-l.us));
  const x3=X(b,v+lo*(w-v)),x4=X(b,v+hi*(w-v)),y1=down?ga.bottom:ga.y,y2=down?gb.y:gb.bottom;
  const pt=(x,y)=>R(x)+" "+R(y),Y=t=>y1+(y2-y1)*t;
  const x=(a,b,t)=>a+(b-a)*smooth(t);
  // A cubic with linear y has an exact, cheap inverse for pointer inspection.
  // Split twisted ribbons at their crossing to give both halves the same winding.
  const edge=(a,b,t,u)=>{
    const h=(u-t)/3, p=x(a,b,t),q=x(a,b,u);
    return "C"+pt(p+(b-a)*slope(t)*h,Y(t+h))+" "+pt(q-(b-a)*slope(u)*h,Y(u-h))+" "+pt(q,Y(u));
  };
  const cut=[0,1];
  if((x2-x1)*(x4-x3)<0){
    const q=(x2-x1)/((x2-x1)-(x4-x3));
    cut.splice(1,0,.5-Math.sin(Math.asin(1-2*q)/3));
  }
  let d="";
  for(let i=1;i<cut.length;i++){
    const t=cut[i-1],u=cut[i],m=(t+u)/2,ord=x(x1,x3,m)<=x(x2,x4,m);
    const [a,b,c,e]=ord?[x1,x3,x2,x4]:[x2,x4,x1,x3];
    d+="M"+pt(x(a,b,t),Y(t))+"H"+R(x(c,e,t))+edge(c,e,t,u)+"H"+R(x(a,b,u))+edge(a,b,u,t)+"Z";
  }
  return {x1,x2,x3,x4,y1,y2,d};
}

const bpText=n=>n>=1e6?n/1e6+" Mb":n>=1000?n/1000+" kb":n+" bp";
function chooseMain(lanes){
  const selected=$("primary").value;
  if(selected)return lanes.find(([t])=>selected==="track:"+t.name);
  return lanes.find(([t])=>t.role==="primary")||lanes[0];
}
let keyRows=[],pageNum=0;
function showKeyPage(){
  const term=$("keyFilter").value.toLowerCase(),matches=keyRows.filter(r=>r.text.toLowerCase().includes(term));
  const per=35,last=Math.max(0,Math.ceil(matches.length/per)-1);pageNum=Math.min(last,Math.max(0,pageNum));
  const list=$("keyItems");list.replaceChildren();
  for(const r of matches.slice(pageNum*per,(pageNum+1)*per)){
    const p=document.createElement("p"),sw=document.createElement("i");sw.style.background=r.color;
    p.append(sw,document.createTextNode(r.text));list.append(p);
  }
  $("keyPrev").disabled=pageNum===0;$("keyNext").disabled=pageNum===last;
  $("keyPage").textContent=(pageNum+1)+" / "+(last+1);
}
function openKey(){pageNum=0;$("keyFilter").value="";showKeyPage();$("fullKey").showModal()}
$("openKey").onclick=openKey;$("closeKey").onclick=()=>$("fullKey").close();
$("keyPrev").onclick=()=>{pageNum--;showKeyPage()};$("keyNext").onclick=()=>{pageNum++;showKeyPage()};
$("keyFilter").oninput=()=>{pageNum=0;showKeyPage()};
function chunks(paths,attrs){
  for(let i=0;i<paths.length;i+=384)el("path",{...attrs,d:paths.slice(i,i+384).join("")});
}
function drawKey(left,visible,bedKeys){
  let y=23;
  const head=s=>{label(left,y,s,11,{"font-weight":"bold"});y+=15};
  const entry=(c,s,style="box")=>{
    if(style==="box")el("rect",{x:left,y:y-8,width:11,height:9,fill:c,stroke:"#656565","stroke-width":.45});
    else el("path",{d:"M"+left+" "+(y-4)+"h13",fill:"none",stroke:c,"stroke-width":1.6,
      "stroke-dasharray":style==="dash"?"2 2":"none"});
    fitted(left+17,y,s,150,10.5);y+=14;
  };
  const paf=visible.filter(r=>r.l.kind==="alignment"),events=new Set(visible.filter(r=>r.l.kind!=="alignment").map(r=>r.l.kind));
  if(paf.length){
    const used=new Set(paf.map(r=>color(r.l)));
    head($("mode").value==="identity"?"Whole PAF record identity":"PAF alignment");
    if($("mode").value==="native"){
      for(const [kind,c] of Object.entries(nativeColors))if(used.has(c))entry(c,kind);
      if(used.has(forward))entry(forward,"Other alignments");
    }else if($("mode").value==="identity"){
      for(const [,c,s] of [...idBins,[null,missing,"Not reported"]])if(used.has(c))entry(c,s);
    }else{
      if(used.has(forward))entry(forward,D.combined_evidence?"Previous PAF (+)":"Forward (+)");
      if(used.has(reverse))entry(reverse,D.combined_evidence?"Previous PAF (−)":"Reverse (−)");
      if(used.has(anchorForward))entry(anchorForward,"Flank realignment (+)");
      if(used.has(anchorReverse))entry(anchorReverse,"Flank realignment (−)");
    }
    if(paf.some(r=>r.l.ambiguity))entry(ambColor,"Multiple placements","dash");
    y+=6;
  }
  if(events.size){
    head("External evidence");
    for(const k of events)entry(eventColor(k),k.replace(/_/g," "),k==="deletion"?"line":"box");
    y+=6;
  }
  keyRows=[];
  if(bedKeys.size){
    head("Annotation tracks");
    for(const [name,colors] of bedKeys){
      const cats=[];
      for(const [c,v] of colors)for(const [s,count] of v.names){
        cats.push({c,s,count});keyRows.push({color:c,text:name+" · "+s});
      }
      const main=[...ges.values()].some(g=>g.main&&g.main[0].name===name);
      if(colors.size===1&&(!main||cats.length===1&&cats[0].s===name)){entry(colors.keys().next().value,name);continue}
      fitted(left,y,name,164,10.5);y+=12;
      const values=[...colors];
      const isGC=values.every(([,v])=>Number.isFinite(v.gcMin));
      if(isGC)values.sort((a,b)=>a[1].gcMin-b[1].gcMin);
      if(isGC){
        const w=Math.min(13,144/values.length);
        values.forEach(([c],i)=>el("rect",{x:left+i*w,y:y-7,width:w,height:7,fill:c}));
        y+=12;
        if(isGC){const lo=Math.min(...values.map(v=>v[1].gcMin)),hi=Math.max(...values.map(v=>v[1].gcMax));
          label(left,y-1,lo+"–"+hi+"% GC observed",10);y+=14}
      }else{
        const binKey=s=>{
          if(s==="0 (reported)"||s==="0%")return -Infinity;
          if(s==="No score")return Infinity;
          const match=s.match(/^[[(](-?\d+(?:\.\d+)?),/);
          return match?Number(match[1]):NaN;
        };
        const ordered=cats.every(v=>!Number.isNaN(binKey(v.s)));
        cats.sort(ordered?(a,b)=>binKey(a.s)-binKey(b.s):(a,b)=>b.count-a.count||a.s.localeCompare(b.s));
        const limit=ordered?12:5;
        for(const cat of cats.slice(0,limit))entry(cat.c,cat.s);
        if(cats.length>limit){
          const more=label(left,y,limit+" of "+nf(cats.length)+" · Full key ›",10,{role:"button",tabindex:0,
            fill:"#345e78","text-decoration":"underline",cursor:"pointer"});
          more.addEventListener("click",openKey);more.onkeydown=e=>{if(e.key==="Enter")openKey()};y+=15;
        }
      }
    }
    y+=6;
  }
  const step=Math.min(maxSpan,tickStep(44/px)),w=step*px;
  if(w<=150){
    el("path",{class:"scale-bar",d:"M"+left+" "+(y-4)+"v4h"+R(w)+"v-4",stroke:"#292929",fill:"none","stroke-width":1});
    label(left,y+13,bpText(step),10.5);
  }else label(left,y+13,"1 bp = "+R(px)+" px",10.5);
  y+=24;
  if(Number($("mq").value)>0){label(left,y,"PAF MAPQ ≥ "+$("mq").value,10);y+=13}
  if($("strand").value){label(left,y,"PAF strand: "+$("strand").value,10);y+=13}
  if($("ambOnly").checked){label(left,y,"Multiple placements only (PAF)",10);y+=13}
  return y;
}
function draw(){
  cancelAnimationFrame(frame);frame=0;svg.replaceChildren();ges=new Map();records=[];hits=[];choice=0;pinned=false;highlight=null;
  renderedWidth=vp.clientWidth;
  const detail=$("layoutMode").value==="detail",bar=18;
  base=detail?Math.max(560,Math.min(1050,renderedWidth-gutter-210)):Math.min(510,Math.max(365,renderedWidth-gutter-210));
  px=base/maxSpan*zoom;
  const keyX=Math.ceil(gutter+base*zoom+24);
  full=keyX+179;svg.setAttribute("width",full);svg.setAttribute("font-family","Arial,Helvetica,sans-serif");
  svg.setAttribute("data-layout",detail?"detail":"compact");el("title",{},D.title);
  const bg=el("rect",{width:full,fill:"white"});
  const stripLayouts=D.rows.map(r=>{
    const lanes=tracks.map((t,i)=>[t,i]).filter(([t,i])=>t.row===r.id&&activeTracks.has(i));
    const main=chooseMain(lanes),aux=lanes.filter(v=>v!==main);
    return {r,main,aux,height:(detail?22:0)+bar+aux.length*(detail?15:4)};
  });
  const stripTotal=stripLayouts.reduce((s,g)=>s+g.height,0),tallest=stripLayouts.reduce((s,g)=>Math.max(s,g.height),0);
  const gap=detail?133:Math.max(122,Math.ceil(tallest*2.4),
    Math.ceil((base/1.65-stripTotal)/Math.max(1,D.rows.length-1)));
  const skipped=new Set((D.stats?.pairs||[]).filter(p=>p.status==="not_compared").map(p=>p.upper));
  let cursor=detail?35:18;
  for(let i=0;i<stripLayouts.length;i++){
    const {r,main,aux,height}=stripLayouts[i];
    const rail=cursor+(detail?22:0);
    const bottom=cursor+height;
    const noBand=i+1<stripLayouts.length&&(r.missing||stripLayouts[i+1].r.missing);
    ges.set(r.id,{y:cursor,bottom,rail,main,aux});cursor=bottom+(!detail&&(skipped.has(r.id)||noBand)?24:gap);
  }
  const batches=new Map(),marks=[],deletions=[],bedKeys=new Map();
  const mq=Math.max(0,Math.min(254,Number($("mq").value)||0));
  D.links.forEach((l,i)=>{
    if(!enabled.has(l.kind))return;
    const paf=l.kind==="alignment";
    if(paf&&(($("ambOnly").checked&&!l.ambiguity)||($("strand").value&&l.strand!==$("strand").value)||
        (mq>0&&(l.mapq==null||l.mapq===255||l.mapq<mq))))return;
    const geom=ribbon(l);if(!geom)return;
    const rec={l,i,...geom};records.push(rec);
    if(l.kind==="deletion"){deletions.push(rec);return}
    const layer=paf?(l.strand==="-"?1:0):2,c=color(l),key=layer+"|"+c;
    if(!batches.has(key))batches.set(key,{layer,c,paths:[]});
    batches.get(key).paths.push(geom.d);
    if(paf&&l.ambiguity)marks.push("M"+R(geom.x1)+" "+(geom.y1+Math.sign(geom.y2-geom.y1)*2)+"H"+R(geom.x2));
  });
  for(const {layer,c,paths} of [...batches.values()].sort((a,b)=>a.layer-b.layer)){
    chunks(paths,{class:layer===2?"event-bands":"paf-bands",fill:c,"fill-opacity":layer===0 ? .86 : .76,
      stroke:layer===0?"#a9a9a9":c,"stroke-width":layer===0 ? .42 : .6,"stroke-opacity":.85});
  }
  chunks(marks,{class:"ambiguity-marks",fill:"none",stroke:ambColor,"stroke-width":1,"stroke-dasharray":"2 2"});
  for(const d of deletions){
    const upper=Math.abs(d.x2-d.x1)>=Math.abs(d.x4-d.x3);
    const [a,b,y,other]=upper?[d.x1,d.x2,d.y1,d.y2]:[d.x3,d.x4,d.y2,d.y1];
    const side=Math.sign(other-y),yy=y+5*side,mid=(a+b)/2,c=eventColor("deletion");
    d.d="M"+R(a)+" "+(yy-3*side)+"V"+yy+"H"+R(b)+"v"+(-3*side);
    d.bracket={a:Math.min(a,b),b:Math.max(a,b),y:yy,mid,ty:yy+(side>0?12:-5)};
    el("path",{class:"event-bands",d:d.d,stroke:c,fill:"none","stroke-width":1.5});
    label(mid,d.bracket.ty,"Deletion",10,{"text-anchor":"middle",fill:c,"paint-order":"stroke",stroke:"white","stroke-width":2});
  }
  for(const pair of D.stats?.pairs||[]){
    if(pair.status!=="not_compared")continue;
    const a=ges.get(pair.upper),b=ges.get(pair.lower);
    if(a&&b)label(gutter,(a.bottom+b.y)/2+3,"Not compared",11,
      {class:"comparison-status","font-style":"italic","data-upper":pair.upper,"data-lower":pair.lower});
  }
  const links=records.slice();
  function annotation(r,pair,yy,h){
    const [t,ti]=pair,width=(r.end-r.start)*px,groups=new Map();
    t.items.forEach((item,ii)=>{
      const s=Math.max(r.start,item.start),e=Math.min(r.end,item.end);if(s>=e)return;
      const a=X(r,s),b=X(r,e),w=Math.min(width,Math.max(.8,Math.abs(b-a))),x=Math.min(Math.min(a,b),gutter+width-w);
      const c=bedColor(item.color),d="M"+R(x)+" "+yy+"h"+R(w)+"v"+h+"h-"+R(w)+"Z";
      if(!groups.has(c))groups.set(c,[]);groups.get(c).push(d);
      records.push({item,t,ti,ii,x,w,y:yy,h,d});
      const trackKey=t.legendName||t.name;
      if(!bedKeys.has(trackKey))bedKeys.set(trackKey,new Map());
      const colors=bedKeys.get(trackKey);if(!colors.has(c))colors.set(c,{names:new Map(),gcMin:Infinity,gcMax:-Infinity});
      const meta=colors.get(c),gc=/^GC\s+([\d.]+)%$/i.exec(item.label);
      const category=String(item.label??t.name);meta.names.set(category,(meta.names.get(category)||0)+1);
      if(gc){meta.gcMin=Math.min(meta.gcMin,+gc[1]);meta.gcMax=Math.max(meta.gcMax,+gc[1])}
    });
    for(const [c,ds] of groups)chunks(ds,{class:"annotation-bands",fill:c});
  }
  for(const r of D.rows){
    const {rail,main,aux}=ges.get(r.id),width=(r.end-r.start)*px;
    const name=label(gutter-9,rail+13,r.label+(flipped.has(r.id)?" ←":""),12,{"text-anchor":"end",class:"row-label"});
    if(name.getComputedTextLength()>gutter-12){name.setAttribute("textLength",gutter-12);name.setAttribute("lengthAdjust","spacingAndGlyphs")}
    if(r.missing){
      label(gutter+7,rail+13,"No supported window in this chain",11,{class:"missing-window",fill:"#596770"});
      continue;
    }
    const where=region(r.id,r.start,r.end)+" · 0-based, half-open";el("title",{},where,name);
    const axis=el("rect",{class:"region-strip",x:gutter,y:rail,width,height:bar,fill:"#e8e8e8",stroke:"#777","stroke-width":.55});
    el("title",{},where,axis);
    if(detail){
      fitted(8,rail-8,r.chrom+" "+fmt(r.start,r.end),gutter-18,10);
      const step=tickStep(110/px);
      for(let bp=Math.ceil(r.start/step)*step;bp<=r.end;bp+=step){
        const x=X(r,bp);el("path",{d:"M"+R(x)+" "+rail+"v-3",stroke:"#555"});
        label(x,rail-6,nf(bp),9,{"text-anchor":x<gutter+25?"start":"middle"});if(bp+step===bp)break;
      }
    }
    if(main)annotation(r,main,rail+1,bar-2);
    aux.forEach((pair,j)=>{
      const yy=rail+bar+1+j*(detail?15:4),h=detail?8:3;
      if(detail)fitted(12,yy+7,pair[0].name,gutter-20,10);
      el("rect",{class:"subtrack-bed",x:gutter,y:yy,width,height:h,fill:"#ececec"});
      annotation(r,pair,yy,h);
    });
  }
  const keyEnd=drawKey(keyX,links,bedKeys),height=Math.max(cursor-gap+18,keyEnd+8);
  bg.setAttribute("height",height);svg.setAttribute("height",height);svg.setAttribute("viewBox","0 0 "+full+" "+height);
  $("zoom").textContent=zoom+"×";$("minus").disabled=zoom<=1;$("plus").disabled=zoom>=64;
  $("count").textContent=nf(links.length)+" / "+nf(D.links.length)+" links · "+nf(records.length-links.length)+" annotations";
  inspect();
}

function describe(rec){
  if(rec.item){const {item,t}=rec;return ["Annotation · "+t.name,region(t.row,item.start,item.end),
    "Label: "+info(item.label),"Source: "+info(item.source??t.source)]}
  const {l,i}=rec, paf=l.kind==="alignment";
  const evidence=!D.combined_evidence?"PAF alignment":l.evidence==="anchored"?"50 kb flank realignment":"Previous PAF";
  const out=[(paf?evidence:"Externally supplied event: "+l.kind)+" · link #"+i,
    region(l.upper,l.us,l.ue),region(l.lower,l.ls,l.le),"Input strand: "+info(l.strand)+
    "   |   MAPQ: "+(l.mapq===255||l.mapq_raw===255?"255 (unavailable)":info(l.mapq)),
    "Source: "+info(l.source)+(l.source_line==null?"":paf?":"+l.source_line:
      " ("+info(l.source_file)+":"+l.source_line+")")];
  if(paf){
    out.push("Whole PAF record identity: "+(l.identity==null?"not reported":(100*l.identity).toFixed(3)+"%"));
    if(l.nativeSvType)out.push("AutoKyS: "+l.nativeSvType+" · "+l.nativeSvIds.join(", "));
    if(l.mapping_status)out.push("Mapping status: "+l.mapping_status);
    if(l.ambiguity){out.push("Multiple placements · ambiguous mapping");
      for(const w of l.ambiguity_evidence||[]){
        const loc=s=>s?region(s.row,s.start,s.end):"not reported";
        out.push("Witness link #"+w.partner_link_index+" · shared "+w.shared_side+": "+loc(w.shared),
          "Overlap: "+nf(w.overlap_bp)+" bp; fractions (self, partner): "+w.fraction_self+", "+w.fraction_partner,
          "Opposite intervals: "+loc(w.opposite_self)+" / "+loc(w.opposite_partner),
          "Witness sources: "+info(w.self_source_id)+" / "+info(w.partner_source_id));
      }
    }
  }else out.push("Event label supplied by source; not called by this viewer.");
  return out;
}
function inspect(){
  if(highlight)highlight.remove();highlight=null;$("tip").hidden=true;
  const rec=hits[choice], pool=hits.length||records.length;
  $("prev").disabled=$("next").disabled=!pool;$("clear").disabled=!pinned;
  if(!rec){$("detail").textContent=records.length?"No record selected.":"No visible records.";return}
  const lines=describe(rec);
  $("detail").textContent=(pinned?"Pinned":"Hover")+" · "+nf(choice+1)+" / "+nf(hits.length)+"\n"+lines.join("\n");
  highlight=el("path",{d:rec.d,fill:"none",stroke:"#122f34","stroke-width":2,"pointer-events":"none",
    "data-inspection":"true"});
}
function locate(ev){
  const pt=svg.createSVGPoint();pt.x=ev.clientX;pt.y=ev.clientY;
  const {x,y}=pt.matrixTransform(svg.getScreenCTM().inverse()),found=[];
  for(const r of records){
    if(r.item){if(y>=r.y&&y<=r.y+r.h&&x>=r.x-1&&x<=r.x+r.w+1)found.push(r);continue}
    if(r.bracket){const b=r.bracket;
      if((Math.abs(y-b.y)<=4&&x>=b.a-2&&x<=b.b+2)||(y>=b.ty-10&&y<=b.ty+2&&Math.abs(x-b.mid)<=21))found.push(r);
      continue;
    }
    const f=(y-r.y1)/(r.y2-r.y1);if(f<0||f>1)continue;
    const u=smooth(f),a=r.x1+u*(r.x3-r.x1), b=r.x2+u*(r.x4-r.x2);
    // A pixel normal to a steep edge can span several horizontal pixels.
    const pad=Math.hypot(1,slope(f)*Math.max(Math.abs(r.x3-r.x1),Math.abs(r.x4-r.x2))/Math.abs(r.y2-r.y1));
    if(x>=Math.min(a,b)-pad&&x<=Math.max(a,b)+pad)found.push(r);
  }
  // Match painting priority: supplied events are drawn above PAF alignments.
  const z=r=>r.item?4:r.bracket?3:r.l.kind!=="alignment"?2:r.l.strand==="-"?1:0;
  return found.sort((a,b)=>z(b)-z(a));
}
function pick(ev,click){
  if(pinned&&!click)return;
  hits=locate(ev);choice=0;pinned=click&&hits.length>0;inspect();
  if(hits.length&&!click){
    const tip=$("tip"),lines=describe(hits[0]);
    tip.textContent=lines.slice(0,5).join("\n")+
      (hits[0].l?.ambiguity?"\nMultiple placements":"")+(hits.length>1?"\n"+nf(hits.length)+" overlapping records":"");
    tip.hidden=false;tip.style.left=Math.max(2,Math.min(innerWidth-tip.offsetWidth-3,ev.clientX+14))+"px";
    tip.style.top=Math.max(2,Math.min(innerHeight-tip.offsetHeight-3,ev.clientY+12))+"px";
  }
}
svg.onpointermove=e=>{if(!pinned){cancelAnimationFrame(frame);frame=requestAnimationFrame(()=>pick(e,false))}};
svg.onpointerleave=()=>{cancelAnimationFrame(frame);if(!pinned){hits=[];choice=0;inspect()}};
svg.onclick=e=>{cancelAnimationFrame(frame);pick(e,true)};
function cycle(step){
  if(!hits.length){hits=records;choice=step>0?0:hits.length-1}
  else choice=(choice+step+hits.length)%hits.length;
  pinned=!!hits.length;inspect();
}
$("prev").onclick=()=>cycle(-1);$("next").onclick=()=>cycle(1);
$("clear").onclick=()=>{pinned=false;hits=[];choice=0;inspect()};
function changeZoom(z){
  const center=(vp.scrollLeft+vp.clientWidth/2-gutter)/px;
  zoom=Math.max(1,Math.min(64,z));draw();vp.scrollLeft=gutter+center*px-vp.clientWidth/2;
}
$("plus").onclick=()=>changeZoom(zoom*2);$("minus").onclick=()=>changeZoom(zoom/2);
$("right").onclick=()=>{vp.scrollLeft+=vp.clientWidth*.7};$("left").onclick=()=>{vp.scrollLeft-=vp.clientWidth*.7};
$("flip").onclick=()=>{const id=$("row").value;if(flipped.has(id))flipped.delete(id);else flipped.add(id);draw()};
$("reset").onclick=()=>{flipped.clear();initialTurns.forEach(id=>flipped.add(id));zoom=1;vp.scrollLeft=0;draw()};
for(const id of ["ambOnly","mode","mq","strand","primary","layoutMode"])$(id).onchange=()=>{
  if(id==="mq")$("mq").value=Math.min(254,Math.max(0,Math.trunc(Number($("mq").value)||0)));
  draw();
};
function serializeFigure(){
  const copy=svg.cloneNode(true);copy.removeAttribute("id");copy.querySelector("[data-inspection]")?.remove();
  const desc=document.createElementNS(ns,"desc");desc.textContent="Absolute genomic intervals; PAF strand is not an inversion call. External events are supplied evidence.";
  copy.prepend(desc);
  return new XMLSerializer().serializeToString(copy);
}
$("export").onclick=()=>{
  const url=URL.createObjectURL(new Blob([serializeFigure()],{type:"image/svg+xml;charset=utf-8"}));
  const a=document.createElement("a");a.href=url;a.download="local-regions.svg";a.click();setTimeout(()=>URL.revokeObjectURL(url),2000);
};
let resizeTimer;
window.addEventListener("resize",()=>{
  clearTimeout(resizeTimer);
  // The embedded inspector grows on hover; height changes do not alter plot geometry.
  if(vp.clientWidth!==renderedWidth)resizeTimer=setTimeout(()=>{
    if(vp.clientWidth!==renderedWidth)draw();
  },120);
});
draw();
</script></body></html>"""
