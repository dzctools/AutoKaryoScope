"""Offline native-coordinate centromere evidence viewer, with optional local shards.

The builder owns evidence and matrix generation. This module never infers repeat
classes or computes sequence similarity. Coordinates are 0-based, half-open.
"""

import json
import re

from .centromere_triangle import MARKUP as TRIANGLE_MARKUP, SCRIPT as TRIANGLE_SCRIPT
from .centromere_position_view import MARKUP as POSITION_MARKUP, SCRIPT as POSITION_SCRIPT
from .centromere_repeat_heatmap import MARKUP as REPEAT_MARKUP, SCRIPT as REPEAT_SCRIPT


def _local_file(value, extension):
    return isinstance(value, str) and bool(re.fullmatch(
        r"(?:[\w-][\w .-]*/)*[\w-][\w .-]*\." + extension, value,
        re.IGNORECASE)) and all(p not in (".", "..") for p in value.split("/"))


def render_detail(data) -> str:
    """Render schemaVersion=1 as self-contained HTML (optional sibling JS shards).

    Candidate shards set window.AutoKySCandidateData[id]; matrix shards set
    window.AutoKySMatrixData[id]. Shards are trusted local builder output, not
    arbitrary uploaded JavaScript. Shards may wrap JSON as gzip-base64 and need
    DecompressionStream in the browser. Four ready candidate shards are cached.
    Empty repeats without a reported/loaded annotation source mean unknown.
    defaultCandidateId overrides the requested cen:29 example default, when present.
    """
    if data.get("schemaVersion") != 1:
        raise ValueError("Expected schemaVersion 1")

    def interval(a, b):
        if not (type(a) is int and type(b) is int and 0 <= a < b <= 2**53 - 1):
            raise ValueError("Expected safe integer 0-based half-open interval")

    def fraction(v):
        if v is not None and not (type(v) in (float, int) and 0 <= v <= 1):
            raise ValueError("Identity must be a fraction in [0, 1] or null")

    def ids(records):
        found = set()
        for r in records:
            key = r.get("id")
            if not isinstance(key, str) or not key or key in found:
                raise ValueError("Expected unique nonempty string IDs")
            found.add(key)
        return found

    candidates = data.get("candidates", [])
    for audit in data.get("positionAudits", []):
        interval(0,audit["length"])
        for a,b,u,raw in audit.get("coverageBins",[]):
            interval(a,b);fraction(u)
            if u is None or b>audit["length"] or type(raw) not in (int,float) or not 0<=raw<float("inf"):
                raise ValueError("Invalid TRF coverage bin")
    known = ids(candidates)
    for c in candidates:
        interval(c["start"], c["end"])
        w = c.get("window") or c
        interval(w["start"], w["end"])
        if w["start"] > c["start"] or w["end"] < c["end"]:
            raise ValueError("Candidate window must contain its native interval")
        for r in c.get("repeats") or []:
            interval(r["start"], r["end"])
        for track in c.get("tracks") or []:
            for item in track.get("items", []):
                interval(item["start"], item["end"])
        for a, b, score in c.get("periodicity") or []:
            interval(a, b)
            if score is not None and type(score) not in (int, float):
                raise ValueError("Invalid periodicity score")
        if c.get("detailFile") is not None and not _local_file(c["detailFile"], "js"):
            raise ValueError("Unsafe candidate detailFile")
    for key in ("comparisons", "matrices"):
        records = data.get(key, [])
        ids(records)
        for r in records:
            if r["upperId"] not in known or r["lowerId"] not in known:
                raise ValueError("Unknown comparison/matrix candidate ID")
            if key == "comparisons":
                for side in ("upper", "lower"):
                    interval(r[side]["start"], r[side]["end"])
                for link in r.get("links", []):
                    interval(link["us"], link["ue"])
                    interval(link["ls"], link["le"])
                    if link["strand"] not in ("+", "-"):
                        raise ValueError("Expected '+' or '-' strand")
                    fraction(link.get("identity"))
            else:
                interval(*r["upperWindow"])
                interval(*r["lowerWindow"])
                if type(r["binSize"]) is not int or r["binSize"] <= 0:
                    raise ValueError("Invalid matrix binSize")
                nx = (r["upperWindow"][1] - r["upperWindow"][0] + r["binSize"] - 1) // r["binSize"]
                ny = (r["lowerWindow"][1] - r["lowerWindow"][0] + r["binSize"] - 1) // r["binSize"]
                for side, size in (("upper", nx), ("lower", ny)):
                    if any(type(i) is not int or not 0 <= i < size
                           for i in (r.get("missingBins") or {}).get(side, [])):
                        raise ValueError("Missing matrix bin outside window")
                seen = set()
                for cell in r.get("cells") or []:
                    i, j = cell["i"], cell["j"]
                    if not (type(i) is int and type(j) is int and 0 <= i < nx and 0 <= j < ny):
                        raise ValueError("Matrix cell outside window")
                    if (i, j) in seen:
                        raise ValueError("Duplicate matrix cell")
                    seen.add((i, j))
                    fraction(cell.get("identity"))
                    fraction(cell.get("estimatedIdentity"))
                if r.get("dataFile") is not None and not _local_file(r["dataFile"], "js"):
                    raise ValueError("Unsafe matrix dataFile")
    payload = dict(data)
    for key in ("overviewHref", "complexHref"):
        if not _local_file(payload.get(key), "html?"):
            payload[key] = None
    raw = json.dumps(payload, ensure_ascii=True, allow_nan=False, separators=(",", ":"))
    return (_PAGE.replace("@@SELF_MARKUP@@", TRIANGLE_MARKUP)
            .replace("@@SELF_SCRIPT@@", TRIANGLE_SCRIPT)
            .replace("@@POSITION_MARKUP@@", POSITION_MARKUP)
            .replace("@@POSITION_SCRIPT@@", POSITION_SCRIPT)
            .replace("@@REPEAT_MARKUP@@", REPEAT_MARKUP)
            .replace("@@REPEAT_SCRIPT@@", REPEAT_SCRIPT)
            .replace("@@DATA@@", raw.replace("<", "\\u003c")))


_PAGE = r'''<!doctype html>
<html lang="en"><head><meta charset="utf-8"><meta name="viewport" content="width=device-width,initial-scale=1">
<title>Centromere details | AutoKaryoScope</title><style>
*{box-sizing:border-box}body{margin:0;background:#fff;color:#253541;font:13px/1.45 Arial,Helvetica,sans-serif;letter-spacing:0;height:100vh;height:100dvh;display:flex;flex-direction:column;overflow:hidden}header{flex-shrink:0}
header{display:flex;align-items:baseline;flex-wrap:wrap;gap:8px 18px;padding:7px 14px;background:#fafbfc;border-bottom:1px solid #e5e7eb}
header strong{font-size:14px}h1{font-size:14px;font-weight:400;margin:0}nav{margin-left:auto;display:flex;gap:16px}a{color:#15655b}
main{min-width:0;min-height:0;flex:1;overflow:auto;padding-bottom:12px}.toolbar,.band{padding:8px 14px;border-bottom:1px solid #e4e8e9}.tools{display:flex;align-items:center;gap:6px 14px;flex-wrap:wrap}
label{display:inline-flex;align-items:center;gap:6px;max-width:100%}button,select,input{font:inherit;color:inherit}
select,button{background:#fff;border:1px solid #cbd5df;border-radius:4px;padding:4px 7px;max-width:100%;min-width:0}
select{max-width:min(600px,70vw)}button{cursor:pointer}button:disabled{opacity:.5;cursor:default}button.icon{width:30px;height:29px;padding:3px}
:focus-visible{outline:2px solid #15655b;outline-offset:2px}.tabs{display:flex;gap:16px;border-bottom:1px solid #cbd5df;padding:0 14px;overflow:auto}
.tabs button{border:0;border-radius:0;padding:9px 0;white-space:nowrap}.tabs [aria-selected=true]{border-bottom:2px solid #15655b;font-weight:bold}
h2{font-size:13px;margin:4px 0 8px}p{margin:4px 0}.fine{color:#526369}.status{color:#685018}pre{font:12px/1.5 Arial,Helvetica,sans-serif;white-space:pre-wrap;overflow-wrap:anywhere;margin:4px 0}
h1,h2,.tools>span{overflow-wrap:anywhere;min-width:0;max-width:100%}input[type=search]{min-width:0;max-width:65vw;border:1px solid #cbd5df;border-radius:4px;padding:4px 7px}
dl{display:grid;grid-template-columns:max-content minmax(0,1fr) max-content minmax(0,1fr) max-content minmax(0,1fr);gap:3px 12px;margin:0}dt{color:#526369}dd{margin:0;overflow-wrap:anywhere}
.scroll{max-width:100%;overflow:auto;overscroll-behavior-x:contain}svg{display:block;font:12px Arial,Helvetica,sans-serif;max-width:none}
svg .record:focus{outline:none;stroke:#15655b;stroke-width:2}table{border-collapse:collapse;width:100%;font-size:12px}th,td{text-align:left;vertical-align:top;border-bottom:1px solid #e5e7eb;padding:5px 9px;overflow-wrap:anywhere;max-width:300px}th{background:#fafbfc;font-weight:600}td.num,th.num{text-align:right;font-variant-numeric:tabular-nums}
tr.record{cursor:pointer}tr.record[aria-selected=true]{background:#eef6f3}.pagination{display:flex;align-items:center;gap:10px;margin-top:7px}
#composition{min-width:650px}#repeatTable{min-width:850px}
.inspection{flex:0 0 76px;min-height:0;background:#fff;border-top:1px solid #b8c3c5;display:grid;grid-template-columns:150px minmax(0,1fr);gap:12px;height:76px}.inspection.expanded{height:220px;flex-basis:220px}.inspection:not(.active) #pinStatus,.inspection:not(.active) #unpin{display:none}.inspection pre{overflow:auto;min-width:0;max-height:140px}.inspection #recordSummary{white-space:nowrap;overflow:hidden;text-overflow:ellipsis}.inspection #pinStatus{display:inline;margin-right:8px}details{padding:6px 0}summary{cursor:pointer;font-weight:600}details.band>summary{padding:3px 0}#heatmap{display:block;max-width:100%;width:740px;height:auto;border:1px solid #cbd5df;touch-action:pan-y}.empty-evidence{padding:20px 0;max-width:850px}.empty-evidence p{margin:5px 0 12px;color:#526369}.compact-heading{display:flex;align-items:baseline;gap:12px;flex-wrap:wrap}.compact-heading h2{margin:0}.compact-heading details{margin-left:auto}.compact-heading details[open]{width:100%}.compact-heading #loadStatus{font-size:12px;color:#526369}
.inspection>div:first-child>strong{display:block}.legend{display:flex;gap:6px 14px;align-items:center;flex-wrap:wrap;margin:7px 0}.swatch{display:inline-block;width:13px;height:11px;border:1px solid #9aa3aa;margin-right:4px;vertical-align:middle}
[hidden]{display:none!important}.matrix-axes{overflow-wrap:anywhere;max-width:740px}.tag{color:#685018}.source-row{overflow-wrap:anywhere}
#compositionChart{display:grid;gap:4px;max-width:740px;margin:9px 0 13px}.composition-bar{display:grid;grid-template-columns:minmax(110px,1.15fr) minmax(56px,1fr) 60px;gap:8px;align-items:center;overflow-wrap:anywhere}.composition-bar meter{width:100%;height:17px}.composition-bar output{text-align:right;font-variant-numeric:tabular-nums}
@media(max-width:600px){header,.band,.toolbar{padding:7px 9px}.inspection{grid-template-columns:110px minmax(0,1fr);gap:6px}.tools{gap:7px}select{max-width:68vw}dl{grid-template-columns:100px minmax(0,1fr)}.tabs{padding:0 9px;gap:12px}}
</style></head><body>
<header><strong>AutoKaryoScope</strong><h1>Centromere details</h1><nav><a id="overview">Overview</a><a id="complex">Complex</a></nav></header>
<main><div class="toolbar tools"><label>Source <select id="source"></select></label><label>Candidate <select id="candidate"></select></label></div>
<section class="band compact-heading"><h2 id="heading">No candidates reported</h2><span id="loadStatus" role="status"></span><button id="retry" hidden>Retry loading</button><details id="candidateMetadata"><summary>Region metadata</summary><dl id="metadata"></dl><p class="fine">Native coordinates: 0-based, half-open</p></details><p id="hashStatus" class="status" role="status"></p></section>
<div class="tabs" role="tablist" aria-label="Candidate evidence"><button id="tab-details" role="tab" aria-selected="true" aria-controls="details-panel">Details</button><button id="tab-alignments" role="tab" aria-selected="false" aria-controls="alignments-panel" tabindex="-1">Alignments</button><button id="tab-similarity" role="tab" aria-selected="false" aria-controls="similarity-panel" tabindex="-1">Sequence similarity</button><button id="tab-repeats" role="tab" aria-selected="false" aria-controls="repeats-panel" tabindex="-1">Repeat distribution</button></div>
<section id="details-panel" role="tabpanel" aria-labelledby="tab-details">
@@POSITION_MARKUP@@
@@SELF_MARKUP@@
<details class="band" id="annotationDetails"><summary>Annotation tracks</summary><details><summary>Track measurements</summary><p id="trackStatus" class="fine"></p></details><div class="scroll"><svg id="tracks" xmlns="http://www.w3.org/2000/svg" aria-label="Native candidate and repeat intervals"></svg></div></details>
<details class="band" id="repeatData"><summary>Repeat composition and records</summary>
<div class="band tools"><label>Repeat source <select id="repeatSource"></select></label><label>Search repeats <input id="repeatSearch" type="search" aria-label="Search repeat source, type, family or name"></label></div>
<div class="band"><h2>Repeat composition</h2><p class="fine">Union bp within the native candidate, per source / type / family / name; groups are nonexclusive.</p><div id="compositionChart" aria-label="Largest repeat groups by covered fraction"></div><p id="summaryStatus" class="fine"></p><div class="scroll"><table id="composition"></table></div><div class="pagination"><button id="summaryPrev" class="icon" aria-label="Previous composition page" title="Previous composition page">&#8592;</button><output id="summaryPage"></output><button id="summaryNext" class="icon" aria-label="Next composition page" title="Next composition page">&#8594;</button></div></div>
<div class="band"><div class="tools"><h2>Repeat records</h2><button id="repeatExport" title="Export all repeat records as TSV">&#8595; All records TSV</button><span id="repeatCount" class="fine"></span></div><div class="scroll"><table id="repeatTable"></table></div><div class="pagination"><button id="repeatPrev" class="icon" aria-label="Previous repeat page" title="Previous repeat page">&#8592;</button><output id="repeatPage"></output><button id="repeatNext" class="icon" aria-label="Next repeat page" title="Next repeat page">&#8594;</button></div></div>
</details><details class="band"><summary>Sources and predictor evidence</summary><div id="sources"></div><pre id="notes"></pre><details><summary>Raw predictor evidence</summary><pre id="predictor"></pre></details></details>
</section>
<section id="alignments-panel" role="tabpanel" aria-labelledby="tab-alignments" hidden>
<div class="band tools">
<label>Partner <select id="partner"></select></label>
<label>Links <select id="alignmentLayer"><option value="all">All PAF envelopes</option><option value="ordered">Ordered path</option></select></label>
<label><input id="repeatOnly" type="checkbox">Annotation-overlap links</label>
<label>Annotation source <select id="alignmentSource" disabled><option value="">All reported sources</option></select></label>
<button id="pairMatrix" title="Open sequence similarity for this exact pair">Pair heatmap</button>
<button id="alignmentExport" title="Export alignment SVG">&#8595; SVG</button>
<button id="comparisonExport" title="Export full comparison TSV">&#8595; TSV</button>
</div><div class="band"><pre id="comparisonMeta"></pre><p id="alignmentStatus" role="status"></p>
<button id="partnerRetry" hidden>Retry partner repeats</button>
<div class="scroll"><svg id="alignment" xmlns="http://www.w3.org/2000/svg" aria-label="Native pairwise alignment envelopes"></svg></div>
<div class="legend"><span><i class="swatch" style="background:#d6d6d6"></i>PAF +</span><span><i class="swatch" style="background:#ee8a25"></i>PAF -</span><span><i class="swatch" style="background:#25817a"></i>Repeat annotation</span><span><i class="swatch" style="background:#705789"></i>Predicted candidate</span></div>
<details><summary>Comparison measurements and provenance</summary><pre id="comparisonRaw"></pre></details>
</div></section>
@@REPEAT_MARKUP@@
<section id="similarity-panel" role="tabpanel" aria-labelledby="tab-similarity" hidden>
<div class="band tools">
<label id="matrixChoice">Matrix <select id="matrix"></select></label>
<label id="matrixMeasureLabel">Color by <select id="matrixMeasure"><option value="identity">Local identity</option><option value="coverage">Minimum bin coverage</option><option value="strand">PAF strand</option></select></label>
<label id="matrixGuidesLabel"><input id="matrixGuides" type="checkbox" checked>Candidate bounds</label>
<button id="matrixTsv" title="Export reported matrix cells and native coordinates">&#8595; Cells TSV</button>
<button id="matrixRetry" hidden>Retry matrix</button><span id="matrixStatus" role="status"></span></div>
<div class="band"><div id="matrixEmpty" class="empty-evidence" hidden><strong id="matrixEmptyTitle">No computed matrix for this region</strong><p id="matrixEmptyText">No sequence matrix was supplied. This is not a zero-similarity result.</p><div class="tools"><label>Available regions <select id="availableMatrixCandidate"></select></label><button id="openAvailableMatrix">View region</button></div></div>
<div id="matrixFigure"><div id="matrixUpper" class="matrix-axes"></div><canvas id="heatmap" width="740" height="460" tabindex="0" aria-label="Binned sequence comparison"></canvas><div id="matrixLower" class="matrix-axes"></div><div class="legend" id="legend"></div></div>
<details id="matrixEvidence"><summary>Matrix measurements and parameters</summary><pre id="matrixMeta"></pre><pre id="matrixRaw"></pre></details></div></section>
</main><section class="band inspection"><div><strong>Record inspector</strong><p id="pinStatus" class="fine">Unpinned</p><button id="unpin" title="Unpin record">Unpin</button></div><div><div id="recordSummary">No record selected</div><details id="inspectorExpanded"><summary>Full record</summary><pre id="inspector" aria-live="polite">No record selected</pre></details></div></section>
<script type="application/json" id="payload">@@DATA@@</script><script>
"use strict";
const D=JSON.parse(document.getElementById("payload").textContent), $=id=>document.getElementById(id);
const candidates=D.candidates||[], byId=new Map(candidates.map(c=>[c.id,c]));
const candidateCache=new Map(), matrixCache=new Map(), derived=new WeakMap(), unionCache=new WeakMap();
window.AutoKySCandidateData=Object.create(null);window.AutoKySMatrixData=Object.create(null);
const state={id:null,tab:"details",pinned:false,repeatPage:0,summaryPage:0,matrixI:0,matrixJ:0};
const ns="http://www.w3.org/2000/svg", PAGE=50, SVG_LIMIT=1200, PLOT_W=1000, LEFT=155, RIGHT=975;
const nf=n=>Number(n).toLocaleString("en-US",{maximumFractionDigits:3});
const info=v=>v==null?"not reported":typeof v==="object"?JSON.stringify(v,null,2):String(v);
const span=(a,b)=>"["+nf(a)+", "+nf(b)+")", loc=c=>info(c.species)+" / "+info(c.chr)+" "+span(c.start,c.end);
const sourceOf=c=>c.tool||c.source||"Unspecified tool", own=(o,k)=>Object.prototype.hasOwnProperty.call(o,k);
const localJS=p=>typeof p==="string"&&/^(?:[\w\u0080-\uffff-][\w\u0080-\uffff .-]*\/)*[\w\u0080-\uffff-][\w\u0080-\uffff .-]*\.js$/i.test(p)&&!p.split("/").some(x=>x===".."||x===".");
let cacheClock=0;
const effective=c=>{const e=c&&candidateCache.get(c.id);if(e?.value){e.touched=++cacheClock;return e.value}return c};
const current=()=>effective(byId.get(state.id));
const windowOf=c=>c.window||c;
function node(tag,attrs={},text=null,parent=null){const e=document.createElement(tag);for(const [k,v] of Object.entries(attrs))e.setAttribute(k,v);if(text!==null)e.textContent=text;if(parent)parent.append(e);return e}
function svgNode(parent,tag,attrs={},text=null){const e=document.createElementNS(ns,tag);for(const [k,v] of Object.entries(attrs))e.setAttribute(k,v);if(text!==null)e.textContent=text;parent.append(e);return e}
function inspect(record,pin=false){if(state.pinned&&!pin)return;$("inspector").closest(".inspection").classList.add("active");$("inspector").textContent=info(record);const parts=[record.kind||record.name||"Evidence"];if(record.start!=null&&record.end!=null)parts.push(span(record.start,record.end));for(const key of ["upper","lower"])if(record[key]?.start!=null)parts.push((record[key].chr||key)+" "+span(record[key].start,record[key].end));if(record.estimatedIdentityPercent!=null)parts.push(nf(record.estimatedIdentityPercent)+"% estimated ANI");else if(record.identityPercent!=null)parts.push(nf(record.identityPercent)+"% identity");else if(record.identity!=null)parts.push(nf(record.identity*100)+"% identity");if(record.period!=null)parts.push(nf(record.period)+" bp period");if(record.status)parts.push(record.status);$("recordSummary").textContent=parts.join(" | ");$("recordSummary").title=parts.join(" | ");if(pin)state.pinned=true;$("pinStatus").textContent=state.pinned?"Pinned":"Unpinned"}
function clearInspector(){state.pinned=false;$("inspector").closest(".inspection").classList.remove("active");$("pinStatus").textContent="Unpinned";$("inspector").textContent=$("recordSummary").textContent="No record selected"}
function bindRecord(el,record){el.classList.add("record");el.setAttribute("tabindex","0");el.setAttribute("role",el.tagName.toLowerCase()==="tr"?"row":"button");el.setAttribute("aria-label",info(record.name||record.label||record.kind||"Evidence record")+" "+info(record.start??record.us??""));if(el.namespaceURI===ns)svgNode(el,"title",{},info(record));el.addEventListener("pointerenter",()=>inspect(record));el.addEventListener("focus",()=>inspect(record));el.addEventListener("click",()=>{el.focus();inspect(record,true)});el.addEventListener("keydown",e=>{if(e.key==="Enter"||e.key===" "){e.preventDefault();inspect(record,true)}if(e.key==="Escape")clearInspector()})}
function validInterval(r){return r&&Number.isSafeInteger(r.start)&&Number.isSafeInteger(r.end)&&r.start>=0&&r.end>r.start}
function validCandidateShard(v){return v.repeats.every(validInterval)&&["repeatSummary","sources","notes","tracks","periodicity"].every(k=>!own(v,k)||Array.isArray(v[k]))&&(v.tracks||[]).every(t=>t&&Array.isArray(t.items)&&t.items.every(validInterval))&&(v.periodicity||[]).every(p=>Array.isArray(p)&&p.length===3&&validInterval({start:p[0],end:p[1]})&&(p[2]==null||typeof p[2]==="number"&&Number.isFinite(p[2])))}
const validFraction=v=>v==null||Number.isFinite(v)&&v>=0&&v<=1;
function validCells(m,cells){const nx=Math.ceil((m.upperWindow[1]-m.upperWindow[0])/m.binSize),ny=Math.ceil((m.lowerWindow[1]-m.lowerWindow[0])/m.binSize),seen=new Set();return Array.isArray(cells)&&cells.every(c=>{if(!c)return false;const k=c.i+","+c.j;if(seen.has(k))return false;seen.add(k);return Number.isInteger(c.i)&&c.i>=0&&c.i<nx&&Number.isInteger(c.j)&&c.j>=0&&c.j<ny&&["identity","estimatedIdentity","queryCoverage","targetCoverage"].every(name=>validFraction(c[name]))})}
function validMissingBins(m,bins){if(bins==null)return true;return ["upper","lower"].every(side=>{const n=Math.ceil((m[side+"Window"][1]-m[side+"Window"][0])/m.binSize),items=bins[side]||[];return Array.isArray(items)&&items.every(i=>Number.isInteger(i)&&i>=0&&i<n)})}
async function decodeShard(value){if(value?.encoding==null)return value;if(value.encoding!=="gzip-base64")throw Error("Unsupported local payload encoding");if(typeof DecompressionStream!=="function")throw Error("This browser cannot decompress gzip local data (DecompressionStream unavailable)");if(typeof value.payload!=="string")throw Error("Missing gzip-base64 payload");const raw=atob(value.payload),bytes=new Uint8Array(raw.length);for(let i=0;i<raw.length;i++)bytes[i]=raw.charCodeAt(i);const stream=new Blob([bytes]).stream().pipeThrough(new DecompressionStream("gzip"));return JSON.parse(new TextDecoder("utf-8",{fatal:true}).decode(await new Response(stream).arrayBuffer()))}
function trimCandidateCache(){const keep=new Set([state.id]),cmp=comparison(),m=matrix();for(const r of [cmp,m])if(r){keep.add(r.upperId);keep.add(r.lowerId)}const ready=[...candidateCache].filter(([,e])=>e.status==="ready").sort((a,b)=>(a[1].touched||0)-(b[1].touched||0));let count=ready.length;for(const [id] of ready){if(count<=4)break;if(!keep.has(id)){candidateCache.delete(id);count--}}}
function requestShard(record,matrix=false,retry=false){
  const cache=matrix?matrixCache:candidateCache,field=matrix?"cells":"repeats",file=record[matrix?"dataFile":"detailFile"];
  if(Array.isArray(record[field])||!file)return;
  const prior=cache.get(record.id);if(prior&&!retry)return;
  if(prior?.status==="loading")return;
  const entry={status:"loading",value:null};cache.set(record.id,entry);
  const refresh=()=>{
    if(matrix){if(state.tab==="similarity"&&$("matrix").value===record.id)drawMatrix();if(state.tab==="details"&&selfMatrix()?.id===record.id)drawSelfHeatmap();return}
    if(state.id===record.id){renderCandidate();return}
    const active=comparison();
    if(state.tab==="alignments"&&active&&[active.upperId,active.lowerId].includes(record.id))drawAlignment();
  };
  if(!localJS(file)){entry.status="error";entry.error="Unsafe local data path";refresh();return}
  const registry=matrix?window.AutoKySMatrixData:window.AutoKySCandidateData;
  delete registry[record.id];const script=document.createElement("script");script.src=file;script.async=true;
  let timer;
  const fail=message=>{if(entry.status!=="loading")return;clearTimeout(timer);entry.status="error";entry.error=message;delete registry[record.id];script.remove();refresh()};
  script.onerror=()=>fail("Local data file could not be loaded: "+file);
  script.onload=async()=>{if(entry.status!=="loading")return;let value=own(registry,record.id)?registry[record.id]:null;delete registry[record.id];
    try{if(value?.encoding!=null)value=await decodeShard(value);if(entry.status!=="loading")return;
      if(!value||!Array.isArray(value[field])||(matrix?(!validCells(record,value.cells)||!validMissingBins(record,value.missingBins)):!validCandidateShard(value))){fail("Invalid local payload: "+file);return}
      const allowed=matrix?["cells","missingBins"]:["repeats","repeatSummary","sources","notes","tracks","periodicity"];
      entry.value={...record};for(const k of allowed)if(own(value,k))entry.value[k]=value[k];entry.status="ready";entry.touched=++cacheClock;clearTimeout(timer);script.remove();refresh();if(!matrix)trimCandidateCache();
    }catch(error){fail("Local payload decode failed: "+error.message+" | "+file)}
  };
  timer=setTimeout(()=>fail("Local data load timed out: "+file),30000);document.head.append(script);
}
const supplied=s=>/^(?:loaded|complete|ready|reported|empty|no hits)$/i.test(s.status||"");
function repeatAvailable(c,source=""){
  if(!Array.isArray(c.repeats))return false;
  const matches=r=>!source||r.source===source;
  if(c.repeats.some(matches))return true;
  return (c.sources||[]).some(s=>(!source||s.name===source)&&supplied(s))&&!(c.repeatSummary||[]).some(r=>matches(r)&&r.bp>0);
}
function loadLabel(c){const e=candidateCache.get(c.id);if(!Array.isArray(c.repeats)){if(e?.status==="loading")return "Loading repeat records..."+(c.repeatRecordCount>0?" | "+nf(c.repeatRecordCount)+" declared records":"");if(e?.status==="error")return e.error;return "Repeat records not reported"}if(!c.repeats.length&&c.repeatSummary?.length)return "Repeat composition summary available; full interval records not loaded";return c.repeats.length?nf(c.repeats.length)+" repeat records (all sources)":repeatAvailable(c)?"0 records in supplied repeat annotations":"Detailed repeat annotations not supplied; repeat abundance unknown"}
function options(select,records,label,selected){select.replaceChildren();for(const r of records)select.add(new Option(label(r),r.id));if(records.some(r=>r.id===selected))select.value=selected;select.disabled=!records.length}
function fillCandidates(){const s=$("source").value;options($("candidate"),candidates.filter(c=>!s||sourceOf(c)===s),c=>loc(c)+" | "+info(c.name)+" | "+info(c.tool)+" | "+sourceOf(c),state.id)}
function navigation(c){for(const [id,key] of [["overview","overviewHref"],["complex","complexHref"]]){const a=$(id);a.hidden=!D[key];if(D[key]){const w=c&&windowOf(c);a.href=D[key]+(c?"#"+new URLSearchParams({s:c.species,c:c.chr,w:w.start}):"")}}}
function setCandidate(id,writeHash=true){if(!byId.has(id))return;state.id=id;state.repeatPage=state.summaryPage=0;$("repeatSearch").value="";$("repeatSource").value="";clearInspector();if($("source").value&&sourceOf(byId.get(id))!==$("source").value)$("source").value="";fillCandidates();$("candidate").value=id;if(writeHash){const c=byId.get(id);location.hash=new URLSearchParams({id:c.id,s:c.species,c:c.chr,a:c.start,b:c.end}).toString()}renderCandidate()}
function readHash(){const p=new URLSearchParams(location.hash.slice(1));let c=byId.get(p.get("id"));if(!c&&p.has("s")&&p.has("c")&&/^\d+$/.test(p.get("a")||"")&&/^\d+$/.test(p.get("b")||"")){const a=Number(p.get("a")),b=Number(p.get("b"));if(b>a)c=candidates.find(c=>c.species===p.get("s")&&c.chr===p.get("c")&&c.start===a&&c.end===b)}$("hashStatus").textContent=location.hash&&!c?"No candidate matches the URL; showing the current candidate.":"";if(c&&state.id!==c.id)setCandidate(c.id,false);else if(!state.id&&candidates.length){const preferred=byId.has(D.defaultCandidateId)?D.defaultCandidateId:byId.has("cen:29")?"cen:29":candidates[0].id;setCandidate(preferred,false)}}
function renderCandidate(){
  const c=current();if(!c){navigation(null);return}navigation(c);$("heading").textContent=loc(c);$("metadata").replaceChildren();for(const [k,v] of Object.entries({Candidate:c.name,ID:c.id,Tool:c.tool,Source:c.source,"Display window":span(windowOf(c).start,windowOf(c).end)})){node("dt",{},k,$("metadata"));node("dd",{},info(v),$("metadata"))}
  requestShard(byId.get(c.id));$("loadStatus").textContent=loadLabel(c);$("retry").hidden=candidateCache.get(c.id)?.status!=="error";
  repeatControls(c);drawTracks(c);drawComposition(c);drawRepeatTable(c);$("sources").replaceChildren();node("div",{class:"source-row"},"Candidate | "+info(c.tool)+" | "+info(c.source),$("sources"));for(const s of c.sources||[])node("div",{class:"source-row"},info(s.name)+" | "+info(s.status)+" | "+info(s.path)+(s.records==null?"":" | "+nf(s.records)+" source records"),$("sources"));if(!c.sources?.length)node("div",{class:"fine"},"Repeat annotation sources not supplied",$("sources"));$("notes").textContent=(c.notes||[]).map(info).join("\n");$("predictor").textContent=info({score:c.score??null,stats:c.stats??null,predictorDetails:c.predictorDetails??null,declaredRepeatRecordCount:c.repeatRecordCount??null});
  const comparisons=(D.comparisons||[]).filter(x=>x.upperId===c.id||x.lowerId===c.id);options($("partner"),comparisons,x=>loc(byId.get(x.upperId===c.id?x.lowerId:x.upperId))+" | "+x.id,$("partner").value);
  const matrices=(D.matrices||[]).filter(x=>x.upperId===c.id||x.lowerId===c.id);options($("matrix"),matrices,x=>info(x.title)+" | "+x.id,$("matrix").value);
  drawPositionAudit();
  if($("annotationDetails").dataset.candidate!==c.id){$("annotationDetails").open=!matrices.some(m=>isSelfMatrix(m,c.id));$("annotationDetails").dataset.candidate=c.id}
  if(state.tab==="alignments")drawAlignment();if(state.tab==="similarity")drawMatrix();if(state.tab==="details")drawSelfHeatmap();
  if(state.tab==="repeats")drawRepeatHeatmap();
}
function mergeIntervals(intervals){const sorted=intervals.filter(x=>x[1]>x[0]).sort((a,b)=>a[0]-b[0]||a[1]-b[1]),out=[];for(const x of sorted){const last=out[out.length-1];if(last&&x[0]<=last[1])last[1]=Math.max(last[1],x[1]);else out.push(x.slice())}return out}
function repeatControls(c){const old=$("repeatSource").value,names=new Set();for(const r of c.repeats||[])names.add(r.source||"Unspecified");for(const r of c.repeatSummary||[])names.add(r.source||"Unspecified");for(const s of c.sources||[])names.add(s.name||"Unspecified");$("repeatSource").replaceChildren(new Option("All sources",""));for(const s of names)$("repeatSource").add(new Option(s,s));if(names.has(old))$("repeatSource").value=old;$("repeatSource").disabled=!names.size;$("repeatSearch").disabled=!(c.repeats?.length||c.repeatSummary?.length)}
function repeatMatches(r){const source=$("repeatSource").value,query=$("repeatSearch").value.trim().toLowerCase();return (!source||(r.source||"Unspecified")===source)&&(!query||[r.source,r.type,r.family,r.name].map(x=>x??"").join(" ").toLowerCase().includes(query))}
function computeSummaries(c,records){const groups=new Map();for(const r of records){const a=Math.max(c.start,r.start),b=Math.min(c.end,r.end);if(b<=a)continue;const fields={source:r.source??"Unspecified",type:r.type??"Unspecified",family:r.family??"Unspecified",...(r.period==null?{name:r.name??"Unspecified"}:{period:r.period})},key=JSON.stringify(fields);if(!groups.has(key))groups.set(key,{...fields,count:0,intervals:[]});const g=groups.get(key);g.count++;g.intervals.push([a,b])}const out=[];for(const g of groups.values()){const bp=mergeIntervals(g.intervals).reduce((n,x)=>n+x[1]-x[0],0);const {intervals,...rest}=g;out.push({...rest,bp,fraction:bp/(c.end-c.start)})}return out.sort((a,b)=>b.bp-a.bp)}
function summaries(c){if(derived.has(c))return derived.get(c);const out=c.repeatSummary?.length?c.repeatSummary.slice().sort((a,b)=>b.bp-a.bp):computeSummaries(c,c.repeats||[]);derived.set(c,out);return out}
function tableHead(table,columns){table.replaceChildren();const head=node("thead",{},null,table),row=node("tr",{},null,head);for(const label of columns)node("th",{scope:"col"},label,row);return node("tbody",{},null,table)}
function pagination(prefix,page,count){const pages=Math.max(1,Math.ceil(count/PAGE));$(prefix+"Page").textContent=(page+1)+" / "+pages;$(prefix+"Prev").disabled=page===0;$(prefix+"Next").disabled=page>=pages-1}
function drawComposition(c){
  const all=summaries(c),filtered=!!$("repeatSearch").value.trim()&&!!c.repeats?.length,rows=filtered?computeSummaries(c,c.repeats.filter(repeatMatches)):all.filter(repeatMatches),body=tableHead($("composition"),["Source","Type","Family","Name / Reported period","Union bp","Records","Fraction"]);
  const chart=$("compositionChart");chart.replaceChildren();
  for(const r of rows.filter(r=>Number.isFinite(r.fraction)&&r.fraction>0&&r.fraction<=1).sort((a,b)=>b.fraction-a.fraction).slice(0,8)){
    const title=[r.source,r.period==null?(r.name||r.family||r.type):nf(r.period)+" bp"].filter(Boolean).join(" / ");
    const line=node("div",{class:"composition-bar",title:title+" | "+nf(r.bp)+" bp"},null,chart);
    node("span",{},title,line);node("meter",{min:0,max:1,value:r.fraction,"aria-label":title},null,line);node("output",{},(100*r.fraction).toFixed(1)+"%",line);
  }
  state.summaryPage=Math.min(state.summaryPage,Math.max(0,Math.ceil(rows.length/PAGE)-1));for(const r of rows.slice(state.summaryPage*PAGE,(state.summaryPage+1)*PAGE)){const tr=node("tr",{},null,body);for(const v of [r.source,r.type,r.family,r.period==null?r.name:"period "+info(r.period)+" bp",r.bp==null?null:nf(r.bp),r.count==null?null:nf(r.count),r.fraction==null?null:(100*r.fraction).toFixed(2)+"%"])node("td",{},info(v),tr)}$("summaryStatus").textContent=all.length?nf(rows.length)+" matching / "+nf(all.length)+" total groups"+(filtered?" | union of matching records":"")+(!c.repeats?.length?" | supplied summary; full records not loaded":""):repeatAvailable(c)?"No repeat overlap reported within the candidate":"Repeat composition not reported";pagination("summary",state.summaryPage,rows.length);
}
function drawRepeatTable(c){const records=(c.repeats||[]).filter(repeatMatches),body=tableHead($("repeatTable"),["Start","End","Name","Type","Family","Strand","Source","Period","Copies"]);state.repeatPage=Math.min(state.repeatPage,Math.max(0,Math.ceil(records.length/PAGE)-1));for(const r of records.slice(state.repeatPage*PAGE,(state.repeatPage+1)*PAGE)){const tr=node("tr",{},null,body);for(const key of ["start","end","name","type","family","strand","source","period","copies"])node("td",{},info(r[key]),tr);bindRecord(tr,{kind:"Repeat",period:null,copies:null,consensus:null,...r})}$("repeatCount").textContent=loadLabel(c)+(repeatAvailable(c)?" | "+nf(records.length)+" matching records":"");$("repeatExport").disabled=!repeatAvailable(c);pagination("repeat",state.repeatPage,records.length)}
const X=(w,bp)=>LEFT+(bp-w.start)/(w.scaleBp??(w.end-w.start))*(RIGHT-LEFT);
function label(svg,x,y,text,attrs={}){return svgNode(svg,"text",{x,y,fill:"#253541","font-size":12,...attrs},text)}
function axis(svg,w,y,title){
  const end=X(w,w.end), ticks=Math.min(4,Math.max(1,Math.floor((end-LEFT)/130)));
  label(svg,8,y,title);svgNode(svg,"line",{x1:LEFT,x2:end,y1:y-4,y2:y-4,stroke:"#819097"});
  for(let i=0;i<=ticks;i++){const bp=Math.round(w.start+(w.end-w.start)*i/ticks),x=X(w,bp);svgNode(svg,"line",{x1:x,x2:x,y1:y-7,y2:y,stroke:"#819097"});if(i===0||end-LEFT>=110)label(svg,x,y+15,nf(bp),{"text-anchor":i===0?"start":i===ticks?"end":"middle"})}
}
function drawIntervals(svg,items,w,y,title,color){
  const caption=label(svg,8,y+10,title.length>21?title.slice(0,20)+"...":title);svgNode(caption,"title",{},title);
  if(items.length>SVG_LIMIT){const n=410,diff=new Int32Array(n+1);for(const r of items){const a=Math.max(w.start,r.start),b=Math.min(w.end,r.end);if(b<=a)continue;const i=Math.max(0,Math.floor((a-w.start)/(w.end-w.start)*n)),j=Math.min(n,Math.ceil((b-w.start)/(w.end-w.start)*n));diff[i]++;diff[j]--}let count=0;for(let i=0;i<n;i++){count+=diff[i];if(!count)continue;const a=w.start+(w.end-w.start)*i/n,b=w.start+(w.end-w.start)*(i+1)/n,e=svgNode(svg,"rect",{x:X(w,a),y,width:(RIGHT-LEFT)/n,height:13,fill:color,opacity:Math.min(1,.35+Math.log2(count+1)/8)});bindRecord(e,{kind:"Aggregated interval bin",track:title,start:a,end:b,overlappingRecords:count,aggregation:"Record count touching bin; not union bp"})}return}
  for(const r of items){const a=Math.max(w.start,r.start),b=Math.min(w.end,r.end);if(b<=a)continue;const fill=/^#[0-9a-f]{3}(?:[0-9a-f]{3})?$/i.test(r.color)?r.color:color,e=svgNode(svg,"rect",{x:X(w,a),y,width:Math.max(.5,X(w,b)-X(w,a)),height:13,fill,opacity:.8});bindRecord(e,{kind:title,...r})}
}
function repeatLanes(records){let groups=new Map();for(const r of records){const source=r.source||"Unspecified source",detail=r.period!=null?"period "+info(r.period)+" bp":[r.type||"Unspecified",r.family||"Unspecified"].join(" / "),key=source+" | "+detail;if(!groups.has(key))groups.set(key,[]);groups.get(key).push(r)}let collapsed=false;if(groups.size>24){collapsed=true;groups=new Map();for(const r of records){const key=(r.source||"Unspecified source")+" | aggregated classes";if(!groups.has(key))groups.set(key,[]);groups.get(key).push(r)}}return {groups,collapsed}}
function drawScores(svg,items,w,y,title){label(svg,8,y+10,title);svgNode(svg,"line",{x1:LEFT,x2:RIGHT,y1:y+18,y2:y+18,stroke:"#cbd5df"});for(const r of items){const a=Math.max(w.start,r.start),b=Math.min(w.end,r.end);if(b<=a)continue;const known=typeof r.score==="number"&&Number.isFinite(r.score),h=known?Math.max(1,Math.max(0,Math.min(1,r.score))*18):3,e=svgNode(svg,"rect",{x:X(w,a),y:y+18-h,width:Math.max(.5,X(w,b)-X(w,a)),height:h,fill:known?(r.score===0?"#cbd5df":"#547f9b"):"#90969c"});bindRecord(e,{kind:title,...r,displayScale:{minimum:0,maximum:1,outsideRange:"clamped for display only"},evidence:"Reported predictor score; not a repeat class"})}}
function drawTracks(c){
  const svg=$("tracks"),w=windowOf(c);svg.replaceChildren();axis(svg,w,20,"Native bp");let y=54;
  const candidateRecord=Object.fromEntries(["id","species","chr","start","end","name","tool","source"].map(k=>[k,c[k]]));drawIntervals(svg,[candidateRecord],w,y,"Candidate","#4e7a70");y+=30;
  const periodicity=c.periodicity||[],hasOriginal=(c.tracks||[]).some(t=>/periodicity/i.test(t.name||""));
  let numericPeriodicity=!!periodicity.length;
  if(periodicity.length){drawScores(svg,periodicity.map(([start,end,score])=>({start,end,score})),w,y,"Periodicity score");y+=34}
  for(const t of c.tracks||[]){const isPeriod=/periodicity/i.test(t.name||"");if(isPeriod&&periodicity.length)continue;if(isPeriod&&(t.items||[]).some(r=>typeof r.score==="number"&&Number.isFinite(r.score))){drawScores(svg,t.items,w,y,"Periodicity score");numericPeriodicity=true}else drawIntervals(svg,t.items||[],w,y,t.name||"Annotation","#547f9b");y+=34}
  const lanes=repeatLanes(c.repeats||[]),colors=["#25817a","#a45d30","#627f8c","#8b5679","#74743f"];let n=0;
  for(const [name,items] of lanes.groups){drawIntervals(svg,items,w,y,name,colors[n++%colors.length]);y+=30}
  svg.setAttribute("viewBox","0 0 "+PLOT_W+" "+y);svg.setAttribute("width",PLOT_W);svg.setAttribute("height",y);
  const dense=[...lanes.groups.values()].some(items=>items.length>SVG_LIMIT)||(c.tracks||[]).some(t=>t.items?.length>SVG_LIMIT)||periodicity.length>SVG_LIMIT;
  $("trackStatus").textContent=(dense?"Dense interval tracks: 410 position bins, count aggregation; full records retained. ":"")+(lanes.collapsed?"Repeat classes aggregated within source lanes (>24 reported groups). ":"Repeat lanes: source and reported type / family or period. ")+(numericPeriodicity?"Periodicity height: fixed 0-1 score scale (out-of-range values clamped); not a repeat class. ":hasOriginal?"Original periodicity colors and labels; numeric score not reported; not a repeat class. ":"Periodicity not reported. ")+(!repeatAvailable(c)?"Repeat intervals not loaded or not supplied; abundance unknown.":!c.repeats.length?"No records in supplied repeat annotations.":"");
}
function repeatsUnion(c,source=""){c=effective(c);if(!repeatAvailable(c,source))return null;if(!unionCache.has(c))unionCache.set(c,new Map());const cache=unionCache.get(c);if(!cache.has(source))cache.set(source,mergeIntervals(c.repeats.filter(r=>!source||r.source===source).map(r=>[r.start,r.end])));return cache.get(source)}
function overlaps(union,a,b){let lo=0,hi=union.length;while(lo<hi){const m=(lo+hi)>>1;if(union[m][1]<=a)lo=m+1;else hi=m}const out=[];for(let i=lo;i<union.length&&union[i][0]<b;i++)out.push([Math.max(a,union[i][0]),Math.min(b,union[i][1])]);return out}
function intersect(a,b){const out=[];let i=0,j=0;while(i<a.length&&j<b.length){const lo=Math.max(a[i][0],b[j][0]),hi=Math.min(a[i][1],b[j][1]);if(hi>lo)out.push([lo,hi]);if(a[i][1]<b[j][1])i++;else j++}return out}
// All clipping occurs on one fractional PAF axis, including reverse mappings.
function linkSegments(link,upper,lower,upperRepeats=null,lowerRepeats=null){const neg=link.strand==="-",p=neg?link.le:link.ls,q=neg?link.ls:link.le,du=link.ue-link.us,dl=q-p;
  const convert=(intervals,start,delta)=>mergeIntervals(intervals.map(([a,b])=>{const x=(a-start)/delta,y=(b-start)/delta;return [Math.max(0,Math.min(x,y)),Math.min(1,Math.max(x,y))]}));
  let ranges=intersect(convert([[upper.start,upper.end]],link.us,du),convert([[lower.start,lower.end]],p,dl));
  if(upperRepeats!==null&&lowerRepeats!==null)ranges=intersect(ranges,intersect(convert(overlaps(upperRepeats,link.us,link.ue),link.us,du),convert(overlaps(lowerRepeats,link.ls,link.le),p,dl)));
  return ranges.map(([a,b])=>({us:link.us+du*a,ue:link.us+du*b,ls:p+dl*a,le:p+dl*b,t0:a,t1:b}));
}
const comparison=()=> (D.comparisons||[]).find(x=>x.id===$("partner").value);
function pairedMatrix(cmp){return cmp&&(D.matrices||[]).find(m=>m.upperId===cmp.upperId&&m.lowerId===cmp.lowerId&&
  ["upper","lower"].every(side=>m[side+"Window"][0]===cmp[side].start&&m[side+"Window"][1]===cmp[side].end))}
function coverageLabel(metrics,kind){
  if(!metrics?.[kind])return "";
  return metrics[kind].map((bp,i)=>nf(bp)+" / "+nf(metrics.windowBp[i])+" bp ("+(100*bp/metrics.windowBp[i]).toFixed(1)+"%)").join(" | ");
}
function drawAlignment(){
  const svg=$("alignment"),cmp=comparison(),sourceControl=$("alignmentSource"),oldSource=sourceControl.value,names=new Set();
  if(cmp)for(const id of new Set([cmp.upperId,cmp.lowerId])){const c=effective(byId.get(id));for(const r of c.repeats||[])if(r.source)names.add(r.source);for(const s of c.sources||[])if(s.name)names.add(s.name)}
  sourceControl.replaceChildren(new Option("All reported sources",""));for(const name of names)sourceControl.add(new Option(name,name));if(names.has(oldSource))sourceControl.value=oldSource;
  const source=sourceControl.value;svg.replaceChildren();$("partnerRetry").hidden=true;$("alignmentExport").disabled=$("comparisonExport").disabled=$("alignmentSource").disabled=!cmp;
  const metrics=cmp?.orderedSummary, ordered=$("alignmentLayer").value==="ordered";
  $("alignmentLayer").disabled=!metrics;$("pairMatrix").disabled=!pairedMatrix(cmp);
  $("comparisonMeta").textContent=cmp?loc(cmp.upper)+"\n"+loc(cmp.lower)+"\nEstimated PAF envelopes": "No comparison reported for this candidate";
  $("comparisonRaw").textContent=cmp?info({id:cmp.id,upper:cmp.upper,lower:cmp.lower,method:cmp.method,source:cmp.source??null,evidence:cmp.evidence??null,orderedSummary:metrics??null}):"";
  if(!cmp){$("alignmentStatus").textContent="No alignment data";svg.setAttribute("height",0);return}
  const scaleBp=Math.max(cmp.upper.end-cmp.upper.start,cmp.lower.end-cmp.lower.start),uw={...cmp.upper,scaleBp},lw={...cmp.lower,scaleBp};
  svg.setAttribute("viewBox","0 0 1000 349");svg.setAttribute("width",1000);svg.setAttribute("height",349);svgNode(svg,"rect",{width:1000,height:349,fill:"white"});axis(svg,uw,20,"Upper native bp");axis(svg,lw,303,"Lower native bp");
  label(svg,LEFT,338,"Shared bp scale | Native coordinates");
  const endpoints=[cmp.upperId,cmp.lowerId];for(const id of new Set(endpoints))requestShard(byId.get(id));
  for(const [id,w,cy,ry] of [[cmp.upperId,uw,46,70],[cmp.lowerId,lw,267,243]]){
    const c=effective(byId.get(id));drawIntervals(svg,[{start:c.start,end:c.end,id:c.id,name:c.name,source:c.source,tool:c.tool}],w,cy,"Candidate","#705789");
    const records=(c.repeats||[]).filter(r=>!source||r.source===source);
    if(repeatAvailable(c,source))drawIntervals(svg,records,w,ry,source||"All repeat sources","#25817a");else label(svg,LEFT,ry+11,(source||"Repeat annotations")+": "+(candidateCache.get(id)?.status==="loading"?"loading":"not supplied / unavailable"));
  }
  if(ordered&&metrics?.status!=="unique"){
    $("alignmentStatus").textContent=metrics?.status==="ambiguous"?"Tied highest-scoring paths | no single ordered path shown":"No ordered path reported";
    svgNode(svg,"desc",{},$("comparisonRaw").textContent+"\n"+$("alignmentStatus").textContent);return;
  }
  let pairs=null;if($("repeatOnly").checked){
    const u=effective(byId.get(cmp.upperId)),v=effective(byId.get(cmp.lowerId)),names=source?[source]:[...new Set([...(u.repeats||[]).map(r=>r.source),...(u.sources||[]).map(s=>s.name)].filter(Boolean))];
    pairs=names.filter(name=>repeatAvailable(u,name)&&repeatAvailable(v,name)).map(name=>[repeatsUnion(u,name),repeatsUnion(v,name)]);
    if(!pairs.length){$("alignmentStatus").textContent="Repeat-only unavailable | "+(source||"No shared reported source")+" | "+endpoints.map(id=>id+": "+(candidateCache.get(id)?.status==="loading"?loadLabel(effective(byId.get(id))):"selected repeat source not supplied / unavailable")).join("; ")+" | no inference about biological matching";$("partnerRetry").hidden=!endpoints.some(id=>candidateCache.get(id)?.status==="error");svgNode(svg,"desc",{},$("comparisonRaw").textContent+"\n"+$("alignmentStatus").textContent);return}
  }
  const segments=l=>{if(!pairs)return linkSegments(l,cmp.upper,cmp.lower);const ranges=mergeIntervals(pairs.flatMap(([u,v])=>linkSegments(l,cmp.upper,cmp.lower,u,v).map(s=>[s.t0,s.t1]))),p=l.strand==="-"?l.le:l.ls,q=l.strand==="-"?l.ls:l.le;return ranges.map(([a,b])=>({us:l.us+(l.ue-l.us)*a,ue:l.us+(l.ue-l.us)*b,ls:p+(q-p)*a,le:p+(q-p)*b}))};
  const indexes=ordered?metrics.pathIndices:(cmp.links||[]).map((_,i)=>i),coverage=[[],[]];
  let count=0;
  for(const i of indexes){
    const l=cmp.links[i];
    for(const s of segments(l)){
      count++;const x1=X(uw,s.us),x2=X(uw,s.ue),x3=X(lw,s.ls),x4=X(lw,s.le),lower=[Math.min(s.ls,s.le),Math.max(s.ls,s.le)];
      const d=`M${x1} 96 L${x2} 96 C${x2} 150 ${x4} 178 ${x4} 232 L${x3} 232 C${x3} 178 ${x1} 150 ${x1} 96 Z`;
      const e=svgNode(svg,"path",{d,fill:l.strand==="-"?"#ee8a25":"#d6d6d6","fill-opacity":.72,"data-strand":l.strand,"data-link-index":i});
      bindRecord(e,{kind:ordered?"Ordered envelope":"Alignment envelope (approx)",comparison:cmp.id,method:cmp.method,upper:cmp.upper,lower:cmp.lower,...l,linkIndex:i,repeatSource:pairs?(source||"All shared sources"):"not filtered by repeats",displayed:{upper:[s.us,s.ue],lower},clipping:"Estimated from endpoints; not base-resolved"});
      coverage[0].push([s.us,s.ue]);coverage[1].push(lower);
    }
  }
  for(const [i,w,y] of [[0,uw,93],[1,lw,233]])for(const [a,b] of mergeIntervals(coverage[i]))svgNode(svg,"line",{x1:X(w,a),x2:X(w,b),y1:y,y2:y,stroke:"#63737a","stroke-width":2});
  const measured=coverageLabel(metrics,ordered?"pathCoverageBp":"allCoverageBp");
  $("alignmentStatus").textContent=nf(count)+" displayed segments | PAF envelopes (approx.)"+(measured?" | Unfiltered window span (upper / lower): "+measured:"")+(pairs?" | joint repeat intersection (same source)":"")+(count===0?" | No displayed overlap":"");
  svgNode(svg,"desc",{},$("comparisonRaw").textContent+"\n"+$("alignmentStatus").textContent);
}
function identityColor(value){if(value==null)return "#90969c";const t=Math.max(0,Math.min(1,(value-.70)/.30)),a=[222,239,232],b=[21,101,91];return "rgb("+a.map((v,i)=>Math.round(v+(b[i]-v)*t)).join(",")+")"}
const matrixIsEstimate=m=>m.measureKind==="estimatedIdentity";
const similarityValue=c=>c.estimatedIdentity??c.identity;
function coverageColor(v){return !Number.isFinite(v)?"#90969c":`rgb(${Math.round(232-162*v)},${Math.round(239-145*v)},${Math.round(249-105*v)})`}
function strandColor(s){return s==="+"?"#438b87":s==="-"?"#d57835":"#90969c"}
function minBinCoverage(c){return [c.queryCoverage,c.targetCoverage].every(Number.isFinite)?Math.min(c.queryCoverage,c.targetCoverage):null}
const matrixModes={
  identity:{label:"Local identity",color:c=>identityColor(c.identity),legend:[.70,.80,.90,1].map(v=>[Math.round(100*v)+"%",identityColor(v)])},
  coverage:{label:"Minimum bin coverage",color:c=>coverageColor(minBinCoverage(c)),legend:[0,.25,.5,.75,1].map(v=>[Math.round(100*v)+"%",coverageColor(v)])},
  strand:{label:"Selected PAF strand",color:c=>strandColor(c.strand),legend:[["Forward (+)",strandColor("+")],["Reverse (-)",strandColor("-")]]}
};
const matrix=()=> (D.matrices||[]).find(m=>m.id===$("matrix").value);
let matrixGrid=null;
function binPixels(m,side,index,pixels){const length=m[side+"Window"][1]-m[side+"Window"][0];return [index*m.binSize/length*pixels,Math.min(m.binSize,length-index*m.binSize)/length*pixels]}
function matrixReady(m){return Array.isArray(m.cells)&&!/(?:not.?computed|missing|pending|error|failed|unavailable)/i.test(m.status||"")}
function matrixEvidenceRecord(g,i,j){
  if(!g)return {status:"Matrix not reported"};
  const {m,nx,ny}=g,estimated=matrixIsEstimate(m);i=Math.max(0,Math.min(nx-1,i));j=Math.max(0,Math.min(ny-1,j));
  const cell=g.cells.get(i+","+j),outside=m.selfHalf==="upper"&&i>j,missing=g.missingUpper.has(i)||g.missingLower.has(j);
  const coords=(side,index)=>{const c=byId.get(m[side+"Id"]),[a,b]=m[side+"Window"];return {species:c.species,chr:c.chr,start:a+index*m.binSize,end:Math.min(b,a+(index+1)*m.binSize)}};
  const status=!g.ready?"Missing / not computed":outside?"Self-matrix half not exported":missing?"Missing bin: "+info(m.missingBins.reason):estimated?(cell?"Reported estimated ANI":"No reported estimate"):!cell?"No reported alignment":cell.identity==null?"Identity missing":"Reported alignment";
  return {kind:"Sequence similarity bin",matrix:m.id,i,j,upper:coords("upper",i),lower:coords("lower",j),...cell,status,
          identityPercent:estimated||missing||cell?.identity==null?null:cell.identity*100,
          estimatedIdentityPercent:!estimated||missing||cell?.estimatedIdentity==null?null:cell.estimatedIdentity*100,
          method:m.method,parameters:m.parameters,source:m.source};
}
function matrixRecord(i,j){return matrixEvidenceRecord(matrixGrid,i,j)}
function matrixAvailability(m,ready,entry){
  $("matrixFigure").hidden=!ready;$("matrixEmpty").hidden=ready;$("matrixEvidence").hidden=!m;$("matrixChoice").hidden=!m;
  for(const id of ["matrixMeasureLabel","matrixGuidesLabel","matrixTsv"])$(id).hidden=!ready;
  const ids=new Set((D.matrices||[]).filter(x=>x.status==="complete"&&(x.dataFile||Array.isArray(x.cells))).flatMap(x=>[x.upperId,x.lowerId]));
  options($("availableMatrixCandidate"),candidates.filter(c=>ids.has(c.id)),c=>loc(c),$("availableMatrixCandidate").value);
  $("openAvailableMatrix").disabled=!ids.size;
  $("matrixEmptyTitle").textContent=entry?.status==="loading"?"Loading sequence matrix":entry?.status==="error"?"Matrix could not be loaded":"No computed matrix for this region";
  $("matrixEmptyText").textContent=entry?.status==="loading"?"Reading the local matrix file.":entry?.status==="error"?entry.error:"No sequence matrix was supplied. This is not a zero-similarity result.";
}
function drawMatrix(){
  let m=matrix();const canvas=$("heatmap"),ctx=canvas.getContext("2d"),width=canvas.width,height=canvas.height;
  ctx.clearRect(0,0,width,height);matrixGrid=null;$("matrixRetry").hidden=true;
  if(!m){matrixAvailability(null,false,null);$("matrixStatus").textContent="Matrix not reported";$("matrixMeta").textContent=$("matrixRaw").textContent="";$("matrixUpper").textContent=$("matrixLower").textContent="";return}
  requestShard(m,true);const entry=matrixCache.get(m.id);m=entry?.value||m;
  const estimated=matrixIsEstimate(m),measure=$("matrixMeasure");
  measure.options[0].textContent=estimated?"Estimated ANI":"Local identity";
  for(const option of [...measure.options].slice(1))option.disabled=estimated;
  if(estimated)measure.value="identity";
  const mode=estimated?{label:"Estimated ANI",color:c=>identityColor(c.estimatedIdentity),
    legend:[m.parameters.reportingFloorPercent,90,95,100].filter((v,i,a)=>v>=a[0]&&a.indexOf(v)===i).map(v=>[v+"%",identityColor(v/100)])}:matrixModes[measure.value];
  const ready=matrixReady(m),nx=Math.ceil((m.upperWindow[1]-m.upperWindow[0])/m.binSize),ny=Math.ceil((m.lowerWindow[1]-m.lowerWindow[0])/m.binSize);
  const cells=new Map((m.cells||[]).map(c=>[c.i+","+c.j,c]));
  matrixGrid={m,nx,ny,cells,ready,missingUpper:new Set(m.missingBins?.upper||[]),missingLower:new Set(m.missingBins?.lower||[])};
  matrixAvailability(m,ready,entry);
  $("matrixStatus").textContent=entry?.status==="loading"?"Loading matrix...":entry?.status==="error"?entry.error:ready?nf(m.binSize)+" bp bins | "+nf(m.cells.length)+" reported cells":"Missing / not computed";$("matrixRetry").hidden=entry?.status!=="error";
  if(!ready){ctx.fillStyle="#90969c";ctx.fillRect(0,0,width,height);return}
  state.matrixI=Math.min(state.matrixI,nx-1);state.matrixJ=Math.min(state.matrixJ,ny-1);ctx.fillStyle="#fff";ctx.fillRect(0,0,width,height);
  // Round shared boundaries, avoiding artificial stripes between adjacent bins.
  for(const c of m.cells){const [x,w]=binPixels(m,"upper",c.i,width),[y,h]=binPixels(m,"lower",c.j,height),a=Math.round(x),b=Math.round(y);ctx.fillStyle=mode.color(c);ctx.fillRect(a,b,Math.round(x+w)-a,Math.round(y+h)-b)}
  ctx.fillStyle="#90969c";for(const i of matrixGrid.missingUpper){const [x,w]=binPixels(m,"upper",i,width);ctx.fillRect(x,0,w,height)}for(const j of matrixGrid.missingLower){const [y,h]=binPixels(m,"lower",j,height);ctx.fillRect(0,y,width,h)}
  if(m.selfHalf==="upper"){
    ctx.fillStyle="#e1e5e8";
    for(let i=1;i<nx;i++){const [x,w]=binPixels(m,"upper",i,width),[y]=binPixels(m,"lower",i,height);ctx.fillRect(Math.round(x),0,Math.round(x+w)-Math.round(x),Math.round(y))}
  }
  if($("matrixGuides").checked){
    ctx.strokeStyle="#705789";ctx.setLineDash([4,3]);ctx.beginPath();
    for(const [side,pixels] of [["upper",width],["lower",height]]){
      const c=byId.get(m[side+"Id"]),[a,b]=m[side+"Window"];
      for(const edge of [c.start,c.end])if(edge>=a&&edge<=b){
        const pos=Math.max(.5,Math.min(pixels-.5,(edge-a)/(b-a)*pixels));
        if(side==="upper"){ctx.moveTo(pos,0);ctx.lineTo(pos,height)}else{ctx.moveTo(0,pos);ctx.lineTo(width,pos)}
      }
    }
    ctx.stroke();ctx.setLineDash([]);
  }
  const legend=$("legend");legend.replaceChildren();
  for(const [name,color] of [...mode.legend,[estimated?"No reported estimate":"No reported alignment","#fff"],["Missing data / measure","#90969c"],...(m.selfHalf?[["Half not exported","#e1e5e8"]]:[]),...($("matrixGuides").checked?[["Candidate bounds","#705789"]]:[])]){
    const wrap=node("span",{},null,legend),sw=node("i",{class:"swatch"},null,wrap);sw.style.background=color;wrap.append(document.createTextNode(name));
  }
  $("matrixMeta").textContent=info(m.method)+" | "+mode.label+"\n"+(estimated?"Reporting floor: "+m.parameters.reportingFloorPercent+"%. No reported estimate is not zero. Estimated ANI does not provide alignment strand, base-pair coverage or orthology.":"Identity uses the best reported local alignment; the color scale clips below 70%. Minimum bin coverage is the smaller aligned fraction of the two bins. Neither describes full-window orthology.");
  $("matrixRaw").textContent=info({id:m.id,title:m.title,binSize:m.binSize,method:m.method,parameters:m.parameters,source:m.source,status:m.status,missingBins:m.missingBins??null});$("matrixUpper").textContent="Upper (x): "+loc({...byId.get(m.upperId),start:m.upperWindow[0],end:m.upperWindow[1]});$("matrixLower").textContent="Lower (y): "+loc({...byId.get(m.lowerId),start:m.lowerWindow[0],end:m.lowerWindow[1]});
}
@@SELF_SCRIPT@@
@@POSITION_SCRIPT@@
@@REPEAT_SCRIPT@@
function switchTab(name){state.tab=name;for(const t of ["details","alignments","similarity","repeats"]){$(t+"-panel").hidden=t!==name;$("tab-"+t).setAttribute("aria-selected",String(t===name));$("tab-"+t).tabIndex=t===name?0:-1}if(name==="alignments")drawAlignment();if(name==="similarity")drawMatrix();if(name==="details")drawSelfHeatmap();if(name==="repeats")drawRepeatHeatmap()}
function tsv(records,base){const fields=new Set(base);for(const r of records)for(const k of Object.keys(r))fields.add(k);const keys=[...fields],value=v=>v==null?"":(typeof v==="object"?JSON.stringify(v):String(v)).replace(/\t/g,"\\t").replace(/\r/g,"\\r").replace(/\n/g,"\\n");return keys.join("\t")+"\n"+records.map(r=>keys.map(k=>value(r[k])).join("\t")).join("\n")+"\n"}
function download(text,type,name){const url=URL.createObjectURL(new Blob([text],{type})),a=node("a",{href:url,download:name},null,document.body);a.click();a.remove();setTimeout(()=>URL.revokeObjectURL(url),1000)}
$("source").add(new Option("All sources",""));for(const s of new Set(candidates.map(sourceOf)))$("source").add(new Option(s,s));$("source").disabled=!candidates.length;fillCandidates();
$("source").onchange=()=>{fillCandidates();if($("candidate").value!==state.id)setCandidate($("candidate").value)};$("candidate").onchange=()=>setCandidate($("candidate").value);
$("retry").onclick=()=>{requestShard(byId.get(state.id),false,true);renderCandidate()};$("partnerRetry").onclick=()=>{const c=comparison();for(const id of new Set([c.upperId,c.lowerId]))if(candidateCache.get(id)?.status==="error")requestShard(byId.get(id),false,true);drawAlignment()};$("matrixRetry").onclick=()=>{requestShard(matrix(),true,true);drawMatrix()};
$("unpin").onclick=clearInspector;$("partner").onchange=()=>{clearInspector();drawAlignment()};$("repeatOnly").onchange=$("alignmentSource").onchange=drawAlignment;$("matrix").onchange=()=>{clearInspector();state.matrixI=state.matrixJ=0;drawMatrix()};
$("alignmentLayer").onchange=()=>{clearInspector();drawAlignment()};
$("pairMatrix").onclick=()=>{const match=pairedMatrix(comparison());if(match){$("matrix").value=match.id;state.matrixI=state.matrixJ=0;clearInspector();switchTab("similarity")}};
$("matrixMeasure").onchange=$("matrixGuides").onchange=drawMatrix;
$("matrixTsv").onclick=()=>{if(matrixGrid?.ready)download(tsv(matrixGrid.m.cells.map(c=>matrixEvidenceRecord(matrixGrid,c.i,c.j)),["matrix","i","j","upper","lower","identity","queryCoverage","targetCoverage","strand","status"]),"text/tab-separated-values;charset=utf-8","sequence_similarity_cells.tsv")};
$("inspectorExpanded").ontoggle=()=>$("inspector").closest(".inspection").classList.toggle("expanded",$("inspectorExpanded").open);
$("openAvailableMatrix").onclick=()=>{const id=$("availableMatrixCandidate").value;if(byId.has(id)){setCandidate(id);switchTab("similarity")}};
function filterRepeats(){state.repeatPage=state.summaryPage=0;drawComposition(current());drawRepeatTable(current())}$("repeatSource").onchange=filterRepeats;$("repeatSearch").oninput=filterRepeats;
for(const [prefix,key,draw] of [["repeat","repeatPage",drawRepeatTable],["summary","summaryPage",drawComposition]])for(const [suffix,delta] of [["Prev",-1],["Next",1]])$(prefix+suffix).onclick=()=>{state[key]+=delta;draw(current())};
const tabs=["details","alignments","similarity","repeats"];tabs.forEach((t,i)=>{$("tab-"+t).onclick=()=>switchTab(t);$("tab-"+t).onkeydown=e=>{let n;if(e.key==="ArrowRight")n=(i+1)%tabs.length;if(e.key==="ArrowLeft")n=(i+tabs.length-1)%tabs.length;if(e.key==="Home")n=0;if(e.key==="End")n=tabs.length-1;if(n!==undefined){e.preventDefault();switchTab(tabs[n]);$("tab-"+tabs[n]).focus()}}});
$("repeatExport").onclick=()=>{const c=current();if(c&&Array.isArray(c.repeats))download(tsv(c.repeats,["start","end","name","type","family","strand","source","period","copies","consensus"]),"text/tab-separated-values;charset=utf-8","repeats.tsv")};
$("comparisonExport").onclick=()=>{const c=comparison();if(c){const indices=new Set(c.orderedSummary?.pathIndices);download(tsv((c.links||[]).map((l,i)=>({comparisonId:c.id,upperId:c.upperId,lowerId:c.lowerId,upper:c.upper,lower:c.lower,method:c.method,comparisonSource:c.source,comparisonEvidence:c.evidence,linkIndex:i,orderedPath:c.orderedSummary?.status==="unique"?indices.has(i):null,...l})),["comparisonId","upperId","lowerId","upper","lower","method","linkIndex","orderedPath","us","ue","ls","le","strand","identity","mapq","source","evidence"]),"text/tab-separated-values;charset=utf-8","comparison.tsv")}};
$("alignmentExport").onclick=()=>{if(!comparison())return;const copy=$("alignment").cloneNode(true);copy.setAttribute("font-family","Arial,Helvetica,sans-serif");for(const e of copy.querySelectorAll(".record")){e.removeAttribute("tabindex");e.removeAttribute("role")}download(new XMLSerializer().serializeToString(copy),"image/svg+xml;charset=utf-8","alignment.svg")};
function heatPointer(e,pin){if(!matrixGrid)return;const r=$("heatmap").getBoundingClientRect(),m=matrixGrid.m;state.matrixI=Math.max(0,Math.min(matrixGrid.nx-1,Math.floor((e.clientX-r.left)/r.width*(m.upperWindow[1]-m.upperWindow[0])/m.binSize)));state.matrixJ=Math.max(0,Math.min(matrixGrid.ny-1,Math.floor((e.clientY-r.top)/r.height*(m.lowerWindow[1]-m.lowerWindow[0])/m.binSize)));inspect(matrixRecord(state.matrixI,state.matrixJ),pin)}
$("heatmap").onpointermove=e=>heatPointer(e,false);$("heatmap").onclick=e=>{$("heatmap").focus();heatPointer(e,true)};$("heatmap").onfocus=()=>inspect(matrixRecord(state.matrixI,state.matrixJ));$("heatmap").onkeydown=e=>{if(!matrixGrid)return;const moves={ArrowLeft:[-1,0],ArrowRight:[1,0],ArrowUp:[0,-1],ArrowDown:[0,1]};if(moves[e.key]){e.preventDefault();state.matrixI=Math.max(0,Math.min(matrixGrid.nx-1,state.matrixI+moves[e.key][0]));state.matrixJ=Math.max(0,Math.min(matrixGrid.ny-1,state.matrixJ+moves[e.key][1]));inspect(matrixRecord(state.matrixI,state.matrixJ),true)}if(e.key==="Enter"||e.key===" "){e.preventDefault();inspect(matrixRecord(state.matrixI,state.matrixJ),true)}if(e.key==="Escape")clearInspector()};
window.addEventListener("hashchange",readHash);readHash();if(!candidates.length){navigation(null);$("repeatExport").disabled=true;$("repeatPrev").disabled=$("repeatNext").disabled=$("summaryPrev").disabled=$("summaryNext").disabled=true}
</script></body></html>'''
