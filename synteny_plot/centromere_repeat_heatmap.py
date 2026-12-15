"""Native repeat-interval coverage for the offline candidate detail viewer.

No sequence matrix, repeat classification or centromere activity is inferred.
The pure JavaScript engine is shared by the viewer and focused arithmetic tests.
"""

MARKUP = r'''<section id="repeats-panel" role="tabpanel" aria-labelledby="tab-repeats" hidden>
<div class="band tools">
<label>Annotation source <select id="repeatHeatmapSource"></select></label>
<label>Group by <select id="repeatHeatmapGroup"><option value="family">Type / family</option><option value="type">Type</option><option value="source">Source</option></select></label>
<span>20 kb bins</span>
<button id="repeatHeatmapSvg" disabled title="Export the displayed repeat distribution as SVG">&#8595; SVG</button>
<button id="repeatHeatmapPng" disabled title="Export the displayed repeat distribution as PNG">&#8595; PNG</button>
<button id="repeatHeatmapTsv" disabled title="Export every group and bin for the selected annotation source">&#8595; Bins TSV</button>
<button id="repeatHeatmapRetry" hidden>Retry annotations</button>
</div>
<div class="band"><p id="repeatHeatmapStatus" role="status"></p>
<div class="scroll"><div id="repeatHeatmapFigure" style="position:relative;width:1100px">
<canvas id="repeatHeatmap" width="1100" height="222" tabindex="0" aria-label="Repeat interval union coverage in native coordinates" style="display:block;width:1100px;height:222px"></canvas>
<canvas id="repeatHeatmapSelection" width="1100" height="222" aria-hidden="true" style="position:absolute;left:0;top:0;pointer-events:none;width:1100px;height:222px"></canvas>
</div></div>
<div class="pagination" id="repeatHeatmapPagination"><button id="repeatHeatmapPrev" class="icon" aria-label="Previous repeat groups" title="Previous repeat groups">&#8592;</button><output id="repeatHeatmapPage"></output><button id="repeatHeatmapNext" class="icon" aria-label="Next repeat groups" title="Next repeat groups">&#8594;</button></div>
<details><summary>Measurements and provenance</summary><p class="fine">Coverage = interval union bp / actual bin bp, clipped to the native display window. Sources and reported type / family labels are kept separate. Groups are nonexclusive. Annotation coverage is not CENP-A evidence.</p><pre id="repeatHeatmapMeta"></pre></details>
</div></section>'''


ENGINE = r'''
const REPEAT_HEATMAP_BIN=20000;
const repeatSourceName=r=>typeof r.source==="string"&&r.source?r.source:"Unspecified source";
const repeatClassName=value=>value==null||value===""?null:String(value);
function repeatHeatmapSources(c){
  const names=new Set();
  for(const s of c.sources||[])if(typeof s.name==="string"&&s.name)names.add(s.name);
  for(const r of c.repeats||[])names.add(repeatSourceName(r));
  for(const r of c.repeatSummary||[])names.add(repeatSourceName(r));
  return [...names];
}
function repeatHeatmapModel(c,source,groupBy="family"){
  if(!["source","type","family"].includes(groupBy))throw Error("Invalid repeat grouping");
  const w=c.window||c;
  if(!Number.isSafeInteger(w.start)||!Number.isSafeInteger(w.end)||w.start<0||w.end<=w.start)throw Error("Invalid native repeat window");
  const bins=Array.from({length:Math.ceil((w.end-w.start)/REPEAT_HEATMAP_BIN)},(_,i)=>{
    const start=w.start+i*REPEAT_HEATMAP_BIN,end=Math.min(w.end,start+REPEAT_HEATMAP_BIN);
    return {start,end,denominatorBp:end-start};
  });
  const records=(c.repeats||[]).filter(r=>repeatSourceName(r)===source);
  const reported=(c.sources||[]).some(s=>s.name===source&&/^(?:loaded|complete|ready|reported|empty|no hits)$/i.test(s.status||""));
  const summaryOnly=!records.length&&(c.repeatSummary||[]).some(r=>repeatSourceName(r)===source&&r.bp>0);
  const available=Array.isArray(c.repeats)&&!summaryOnly&&(records.length>0||reported);
  const groups=new Map();
  for(const r of records){
    if(!Number.isSafeInteger(r.start)||!Number.isSafeInteger(r.end)||r.start<0||r.end<=r.start)throw Error("Invalid native repeat interval");
    const type=groupBy==="source"?null:repeatClassName(r.type),family=groupBy==="family"?repeatClassName(r.family):null;
    const key=JSON.stringify([type,family]);
    if(!groups.has(key))groups.set(key,{source,type,family,intervals:[]});
    const a=Math.max(w.start,r.start),b=Math.min(w.end,r.end);
    if(b>a)groups.get(key).intervals.push([a,b]);
  }
  if(!groups.size)groups.set("empty",{source,type:null,family:null,intervals:[]});
  const rows=[];
  for(const g of groups.values()){
    const unionBp=new Float64Array(bins.length),sorted=g.intervals.sort((a,b)=>a[0]-b[0]||a[1]-b[1]);
    // Merge first: duplicate and nested annotations must never inflate coverage.
    let a=null,b=null;
    const add=()=>{if(a===null)return;for(let i=Math.floor((a-w.start)/REPEAT_HEATMAP_BIN);i<bins.length&&bins[i].start<b;i++)unionBp[i]+=Math.max(0,Math.min(b,bins[i].end)-Math.max(a,bins[i].start))};
    for(const interval of sorted){if(a===null){[a,b]=interval}else if(interval[0]<=b){b=Math.max(b,interval[1])}else{add();[a,b]=interval}}
    add();rows.push({source:g.source,type:g.type,family:g.family,unionBp});
  }
  rows.sort((a,b)=>JSON.stringify([a.type,a.family]).localeCompare(JSON.stringify([b.type,b.family]),"en"));
  return {source,groupBy,window:{start:w.start,end:w.end},binSize:REPEAT_HEATMAP_BIN,bins,rows,available,summaryOnly,recordCount:records.length};
}
function repeatHeatmapColor(fraction){
  if(fraction==null)return "#d7dde1";
  const colors=[[255,255,255],[198,219,239],[107,174,214],[35,139,141],[0,68,27]],pos=Math.max(0,Math.min(1,fraction))*4,i=Math.min(3,Math.floor(pos)),t=pos-i;
  return "rgb("+colors[i].map((v,k)=>Math.round(v+(colors[i+1][k]-v)*t)).join(",")+")";
}
'''


SCRIPT = ENGINE + r'''
const REPEAT_HM={width:1100,left:280,right:1080,top:112,rowHeight:26,pageSize:24};
const repeatHeatmapCache=new WeakMap();
let repeatGrid=null,repeatHeatmapPage=0,repeatHeatmapRow=0,repeatHeatmapBin=0,repeatHeatmapCandidate=null;
function repeatRowLabel(row,groupBy){
  if(groupBy==="source")return row.source||"Annotation not supplied";
  return groupBy==="type"?row.type??"Type not reported":[row.type??"Type not reported",row.family??"Family not reported"].join(" / ");
}
function repeatHeatmapX(bp){const w=repeatGrid.window;return REPEAT_HM.left+(bp-w.start)/(w.end-w.start)*(REPEAT_HM.right-REPEAT_HM.left)}
function repeatHeatmapRecord(rowIndex,binIndex){
  if(!repeatGrid)return null;
  const row=repeatGrid.rows[rowIndex],bin=repeatGrid.bins[binIndex];if(!row||!bin)return null;
  const unionBp=repeatGrid.available?row.unionBp[binIndex]:null,fraction=unionBp==null?null:unionBp/bin.denominatorBp;
  return {kind:"Repeat distribution bin",candidate:current().id,species:current().species,chr:current().chr,
    source:row.source,type:row.type,family:row.family,groupBy:repeatGrid.groupBy,...bin,binSize:repeatGrid.binSize,
    unionBp,fraction,coveragePercent:fraction==null?null:fraction*100,
    status:fraction==null?"Annotation not supplied / intervals unavailable":nf(fraction*100)+"% | "+nf(unionBp)+" / "+nf(bin.denominatorBp)+" bp (union)",
    method:"Interval union clipped to native display window; groups nonexclusive"};
}
function repeatHeatmapLabel(value,maxWidth,bold=false){
  const ctx=$("repeatHeatmap").getContext("2d");ctx.save();ctx.font=(bold?"bold ":"")+"12px Arial";
  let text=value;
  if(ctx.measureText(value).width>maxWidth){let lo=0,hi=value.length;while(lo<hi){const mid=Math.ceil((lo+hi)/2);if(ctx.measureText(value.slice(0,mid)+"...").width<=maxWidth)lo=mid;else hi=mid-1}text=value.slice(0,lo)+"..."}
  ctx.restore();return text;
}
function repeatHeatmapScene(){
  const {width,left,right,top,rowHeight,pageSize}=REPEAT_HM,g=repeatGrid,c=current(),ops=[],first=repeatHeatmapPage*pageSize,rows=g.rows.slice(first,first+pageSize),bottom=top+rows.length*rowHeight,height=bottom+84;
  const rect=(x,y,width,height,fill,extra={})=>ops.push(["rect",{x,y,width,height,fill,...extra}]);
  const line=(x1,y1,x2,y2,extra={})=>ops.push(["line",{x1,y1,x2,y2,stroke:"#cbd5df",...extra}]);
  const text=(x,y,value,extra={})=>ops.push(["text",{x,y,fill:"#253541","font-size":12,...extra},value]);
  const title=(g.source||"Annotation not supplied")+" | "+info(c.species)+" / "+info(c.chr);
  rect(0,0,width,height,"#fff");text(8,21,repeatHeatmapLabel(title,width-16,true),{"font-weight":"bold","data-full-label":title});
  text(left,42,"Native coordinates (bp, 0-based, half-open)");text(8,67,"Candidate");
  rect(left,56,right-left,12,"#edf0f1");rect(repeatHeatmapX(c.start),56,repeatHeatmapX(c.end)-repeatHeatmapX(c.start),12,"#687480");
  line(left,80,right,80,{stroke:"#819097"});
  for(let i=0;i<=4;i++){const bp=Math.round(g.window.start+(g.window.end-g.window.start)*i/4),x=repeatHeatmapX(bp);line(x,77,x,84,{stroke:"#819097"});text(x,100,nf(bp),{"text-anchor":i===0?"start":i===4?"end":"middle"})}
  rows.forEach((row,j)=>{
    const y=top+j*rowHeight;const title=g.available?repeatRowLabel(row,g.groupBy):"Annotation not supplied";
    text(8,y+17,repeatHeatmapLabel(title,left-24),{"data-full-label":title});
    if(!g.available){
      rect(left,y,right-left,rowHeight,repeatHeatmapColor(null));
      for(let x=left;x<right;x+=12)line(x,y+rowHeight-2,Math.min(right,x+9),y+2,{stroke:"#a5afb7"});
    }else{
      // Equal adjacent colors share a rectangle; native terminal-bin width is retained.
      let start=0,color=repeatHeatmapColor(row.unionBp[0]/g.bins[0].denominatorBp);
      for(let i=1;i<=g.bins.length;i++){
        const next=i<g.bins.length?repeatHeatmapColor(row.unionBp[i]/g.bins[i].denominatorBp):null;
        if(next!==color){const x=repeatHeatmapX(g.bins[start].start),end=repeatHeatmapX(g.bins[i-1].end);rect(x,y,end-x,rowHeight,color);start=i;color=next}
      }
    }
    line(left,y+rowHeight,right,y+rowHeight);
  });
  rect(left,top,right-left,bottom-top,"none",{stroke:"#a5afb7","stroke-width":.6});
  for(const bp of [c.start,c.end])line(repeatHeatmapX(bp),54,repeatHeatmapX(bp),bottom,{stroke:"#705789","stroke-dasharray":"4 3"});
  const ly=bottom+30;for(let i=0;i<200;i++)rect(left+i,ly,1,11,repeatHeatmapColor(i/199));
  for(const [dx,t] of [[0,"0%"],[50,"25%"],[100,"50%"],[150,"75%"],[200,"100%"]])text(left+dx,ly+28,t,{"text-anchor":dx===0?"start":dx===200?"end":"middle"});
  text(left,ly-9,"Interval union coverage");rect(left+250,ly,13,11,repeatHeatmapColor(null),{stroke:"#a5afb7"});line(left+251,ly+10,left+262,ly+1,{stroke:"#819097"});text(left+270,ly+10,"Not supplied");
  line(left+420,ly+6,left+444,ly+6,{stroke:"#705789","stroke-dasharray":"4 3"});text(left+451,ly+10,"Candidate bounds");
  return {ops,width,height,first,rows,bottom};
}
function repeatPaintScene(canvas,scene){
  const ratio=Math.min(window.devicePixelRatio||1,2);canvas.width=scene.width*ratio;canvas.height=scene.height*ratio;canvas.style.height=scene.height+"px";
  const ctx=canvas.getContext("2d");ctx.scale(ratio,ratio);
  for(const [tag,a,value] of scene.ops){
    ctx.fillStyle=a.fill||"#253541";ctx.strokeStyle=a.stroke||"#cbd5df";ctx.lineWidth=a["stroke-width"]||1;ctx.setLineDash(a["stroke-dasharray"]?[4,3]:[]);
    if(tag==="rect"){if(a.fill!=="none")ctx.fillRect(a.x,a.y,a.width,a.height);if(a.stroke)ctx.strokeRect(a.x,a.y,a.width,a.height)}
    if(tag==="line"){ctx.beginPath();ctx.moveTo(a.x1,a.y1);ctx.lineTo(a.x2,a.y2);ctx.stroke()}
    if(tag==="text"){ctx.font=(a["font-weight"]==="bold"?"bold ":"")+(a["font-size"]||12)+"px Arial";ctx.textAlign=a["text-anchor"]==="end"?"right":a["text-anchor"]==="middle"?"center":"left";ctx.fillText(value,a.x,a.y)}
  }
}
function drawRepeatHeatmap(){
  const c=current();if(!c)return;
  const select=$("repeatHeatmapSource"),names=repeatHeatmapSources(c),old=select.value,changed=repeatHeatmapCandidate!==c.id;
  select.replaceChildren();for(const name of names)select.add(new Option(name,name));
  if(!names.length)select.add(new Option("Annotation not supplied",""));else if(names.includes(old))select.value=old;
  select.disabled=!names.length;
  if(changed){repeatHeatmapCandidate=c.id;repeatHeatmapPage=repeatHeatmapRow=repeatHeatmapBin=0}
  const source=select.value,groupBy=$("repeatHeatmapGroup").value,key=JSON.stringify([source,groupBy]);
  if(!repeatHeatmapCache.has(c))repeatHeatmapCache.set(c,new Map());
  const cache=repeatHeatmapCache.get(c);if(!cache.has(key))cache.set(key,repeatHeatmapModel(c,source,groupBy));repeatGrid=cache.get(key);
  const pages=Math.ceil(repeatGrid.rows.length/REPEAT_HM.pageSize);repeatHeatmapPage=Math.max(0,Math.min(pages-1,repeatHeatmapPage));
  repeatHeatmapRow=Math.max(repeatHeatmapPage*REPEAT_HM.pageSize,Math.min(repeatGrid.rows.length-1,(repeatHeatmapPage+1)*REPEAT_HM.pageSize-1,repeatHeatmapRow));
  repeatHeatmapBin=Math.min(repeatGrid.bins.length-1,repeatHeatmapBin);
  const scene=repeatHeatmapScene();repeatPaintScene($("repeatHeatmap"),scene);
  const overlay=$("repeatHeatmapSelection");overlay.width=$("repeatHeatmap").width;overlay.height=$("repeatHeatmap").height;overlay.style.height=scene.height+"px";
  $("repeatHeatmapFigure").style.height=scene.height+"px";
  $("repeatHeatmapPagination").hidden=pages<=1;$("repeatHeatmapPage").textContent=(repeatHeatmapPage+1)+" / "+pages+" | "+nf(repeatGrid.rows.length)+" groups";
  $("repeatHeatmapPrev").disabled=repeatHeatmapPage===0;$("repeatHeatmapNext").disabled=repeatHeatmapPage===pages-1;
  const entry=candidateCache.get(c.id);$("repeatHeatmapRetry").hidden=entry?.status!=="error";
  $("repeatHeatmapStatus").textContent=entry?.status==="loading"?"Loading repeat intervals...":entry?.status==="error"?entry.error:repeatGrid.available?(source+" | "+nf(repeatGrid.recordCount)+" records | "+nf(repeatGrid.rows.length)+" groups | 20 kb bins"):repeatGrid.summaryOnly?"Interval records unavailable; composition summaries are not binned coverage.":(source||"Repeat annotations")+": not supplied / interval records unavailable; coverage unknown.";
  for(const id of ["repeatHeatmapSvg","repeatHeatmapPng","repeatHeatmapTsv"])$(id).disabled=!repeatGrid.available;
  $("repeatHeatmapMeta").textContent=info({source,groupBy,window:repeatGrid.window,candidate:{start:c.start,end:c.end},binSize:repeatGrid.binSize,colorRangePercent:[0,100],zero:"No interval coverage in supplied annotations",missing:"Annotation not supplied / interval records unavailable",annotationSources:(c.sources||[]).filter(s=>s.name===source)});
}
function repeatHeatmapSvg(){
  if(!repeatGrid?.available)return null;
  const scene=repeatHeatmapScene(),svg=document.createElementNS(ns,"svg");
  for(const [k,v] of Object.entries({xmlns:ns,width:scene.width,height:scene.height,viewBox:`0 0 ${scene.width} ${scene.height}`,"font-family":"Arial,Helvetica,sans-serif","font-size":12}))svg.setAttribute(k,v);
  svgNode(svg,"title",{},"Repeat distribution: "+loc(current()));
  svgNode(svg,"desc",{},$("repeatHeatmapMeta").textContent+" | Union bp / actual bin bp; native 0-based half-open coordinates; groups nonexclusive; displayed groups "+(scene.first+1)+"-"+(scene.first+scene.rows.length));
  for(const [tag,attrs,value] of scene.ops){const el=svgNode(svg,tag,attrs,value??null);if(attrs["data-full-label"])svgNode(el,"title",{},attrs["data-full-label"])}
  return new XMLSerializer().serializeToString(svg);
}
function repeatHeatmapTsv(){
  if(!repeatGrid?.available)return null;
  const fields=["candidate","species","chr","source","type","family","groupBy","start","end","binSize","unionBp","denominatorBp","fraction","coveragePercent","status","method"],lines=[fields.join("\t")];
  const cell=v=>v==null?"":String(v).replace(/\t/g,"\\t").replace(/\r/g,"\\r").replace(/\n/g,"\\n");
  for(let row=0;row<repeatGrid.rows.length;row++)for(let bin=0;bin<repeatGrid.bins.length;bin++){const r=repeatHeatmapRecord(row,bin);lines.push(fields.map(k=>cell(r[k])).join("\t"))}
  return lines.join("\n")+"\n";
}
const repeatHeatmapFilename=extension=>"repeat_distribution_"+current().id.replace(/[^a-z0-9_-]/gi,"_")+"."+extension;
function repeatHeatmapSelect(pin=false){
  const record=repeatHeatmapRecord(repeatHeatmapRow,repeatHeatmapBin);if(!record)return;
  if(state.pinned&&!pin)return;
  const overlay=$("repeatHeatmapSelection"),ctx=overlay.getContext("2d"),ratio=overlay.width/REPEAT_HM.width,bin=repeatGrid.bins[repeatHeatmapBin];
  ctx.clearRect(0,0,overlay.width,overlay.height);ctx.save();ctx.scale(ratio,ratio);ctx.strokeStyle="#b34828";ctx.lineWidth=2;
  ctx.strokeRect(repeatHeatmapX(bin.start),REPEAT_HM.top+(repeatHeatmapRow-repeatHeatmapPage*REPEAT_HM.pageSize)*REPEAT_HM.rowHeight,Math.max(1,repeatHeatmapX(bin.end)-repeatHeatmapX(bin.start)),REPEAT_HM.rowHeight);ctx.restore();
  inspect(record,pin);
}
function repeatHeatmapPointer(e,pin=false){
  if(!repeatGrid)return;
  const rect=$("repeatHeatmap").getBoundingClientRect(),x=(e.clientX-rect.left)/rect.width*REPEAT_HM.width,y=(e.clientY-rect.top)/rect.height*(REPEAT_HM.top+Math.min(REPEAT_HM.pageSize,repeatGrid.rows.length-repeatHeatmapPage*REPEAT_HM.pageSize)*REPEAT_HM.rowHeight+84);
  const j=Math.floor((y-REPEAT_HM.top)/REPEAT_HM.rowHeight)+repeatHeatmapPage*REPEAT_HM.pageSize;
  if(x<REPEAT_HM.left||x>=REPEAT_HM.right||y<REPEAT_HM.top||j>=Math.min(repeatGrid.rows.length,(repeatHeatmapPage+1)*REPEAT_HM.pageSize))return;
  if(state.pinned&&!pin)return;
  repeatHeatmapRow=j;repeatHeatmapBin=Math.min(repeatGrid.bins.length-1,Math.floor((x-REPEAT_HM.left)/(REPEAT_HM.right-REPEAT_HM.left)*(repeatGrid.window.end-repeatGrid.window.start)/repeatGrid.binSize));
  repeatHeatmapSelect(pin);
}
$("repeatHeatmapSource").onchange=$("repeatHeatmapGroup").onchange=()=>{clearInspector();repeatHeatmapPage=repeatHeatmapRow=repeatHeatmapBin=0;drawRepeatHeatmap()};
for(const [suffix,delta] of [["Prev",-1],["Next",1]])$("repeatHeatmap"+suffix).onclick=()=>{clearInspector();repeatHeatmapPage+=delta;repeatHeatmapRow=repeatHeatmapPage*REPEAT_HM.pageSize;drawRepeatHeatmap()};
$("repeatHeatmapRetry").onclick=()=>{requestShard(byId.get(state.id),false,true);drawRepeatHeatmap()};
$("repeatHeatmapSvg").onclick=()=>{const text=repeatHeatmapSvg();if(text)download(text,"image/svg+xml;charset=utf-8",repeatHeatmapFilename("svg"))};
$("repeatHeatmapTsv").onclick=()=>{const text=repeatHeatmapTsv();if(text)download(text,"text/tab-separated-values;charset=utf-8",repeatHeatmapFilename("tsv"))};
$("repeatHeatmapPng").onclick=async()=>{
  const text=repeatHeatmapSvg();if(!text)return;const scene=repeatHeatmapScene(),name=repeatHeatmapFilename("png"),url=URL.createObjectURL(new Blob([text],{type:"image/svg+xml"})),image=new Image();
  try{await new Promise((ok,no)=>{image.onload=ok;image.onerror=no;image.src=url});const canvas=document.createElement("canvas");canvas.width=scene.width*2;canvas.height=scene.height*2;canvas.getContext("2d").drawImage(image,0,0,canvas.width,canvas.height);const blob=await new Promise(ok=>canvas.toBlob(ok,"image/png"));if(!blob)throw Error("PNG encoding failed");download(blob,"image/png",name)}catch(error){$("repeatHeatmapStatus").textContent="PNG export failed: "+error.message}finally{URL.revokeObjectURL(url)}
};
$("repeatHeatmap").onpointermove=e=>repeatHeatmapPointer(e);$("repeatHeatmap").onclick=e=>{$("repeatHeatmap").focus();repeatHeatmapPointer(e,true)};
$("repeatHeatmap").onfocus=()=>repeatHeatmapSelect();
$("repeatHeatmap").onkeydown=e=>{
  if(!repeatGrid)return;
  const move={ArrowLeft:[-1,0],ArrowRight:[1,0],ArrowUp:[0,-1],ArrowDown:[0,1]}[e.key];
  if(move){e.preventDefault();repeatHeatmapBin=Math.max(0,Math.min(repeatGrid.bins.length-1,repeatHeatmapBin+move[0]));repeatHeatmapRow=Math.max(0,Math.min(repeatGrid.rows.length-1,repeatHeatmapRow+move[1]));const page=Math.floor(repeatHeatmapRow/REPEAT_HM.pageSize);if(page!==repeatHeatmapPage){repeatHeatmapPage=page;drawRepeatHeatmap()}repeatHeatmapSelect(true)}
  if(e.key==="Enter"||e.key===" "){e.preventDefault();repeatHeatmapSelect(true)}if(e.key==="Escape"){clearInspector();const ctx=$("repeatHeatmapSelection").getContext("2d");ctx.clearRect(0,0,ctx.canvas.width,ctx.canvas.height)}
};
'''
