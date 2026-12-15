"""Coordinate-aligned triangular self-similarity for the candidate detail page.

The midpoint/separation projection and palette follow the user's
seal_article_centromere.py. Matrix values are supplied evidence, never inferred
from the picture, mirrored, or filled along the diagonal.
"""

MARKUP = r'''<div class="band" id="selfPanel"><div class="tools"><h2>Local self-similarity</h2>
<label>Window <select id="selfMatrix"></select></label>
<label>Direction <select id="selfDirection"><option value="upper">Earlier target / later query</option><option value="lower">Later target / earlier query</option></select></label>
<button id="selfRetry" hidden>Retry matrix</button>
<button id="selfFull" title="Open the full directional matrix">Full matrix</button>
<button id="selfSvg" title="Export triangle and annotation tracks as SVG">&#8595; SVG</button>
<button id="selfPng" title="Export triangle and annotation tracks as PNG">&#8595; PNG</button>
<button id="selfTsv" title="Export the displayed directional cells and native coordinates">&#8595; TSV</button></div>
<div class="tools"><span id="selfStatus" role="status"></span><details><summary>Measurements</summary><p id="selfMeta" class="fine"></p></details></div>
<div class="scroll" id="selfFigure"><svg id="selfTracks" xmlns="http://www.w3.org/2000/svg" aria-label="Repeat annotations and candidate interval aligned to the heatmap"></svg>
<canvas id="selfHeatmap" width="1000" height="480" tabindex="0" aria-label="Triangular local sequence similarity; both coordinates are on the selected chromosome" style="display:block;width:1000px;max-width:none;height:480px"></canvas></div>
</div>'''

SCRIPT = r'''
const SELF_TOP=0, SELF_BOTTOM=410, SELF_HEIGHT=480;
let selfGrid=null;
const selfMatrix=()=> (D.matrices||[]).find(m=>m.id===$("selfMatrix").value);
const isSelfMatrix=(m,id)=>m.upperId===id&&m.lowerId===id&&m.upperWindow[0]===m.lowerWindow[0]&&m.upperWindow[1]===m.lowerWindow[1];
function selfColor(v){
  if(v==null)return "#90969c";
  const stops=[[247,247,247],[199,217,239],[129,166,213],[246,232,166],[239,138,98],[157,23,77]];
  const pos=Math.max(0,Math.min(1,(v-.8)/.2))*5,i=Math.min(4,Math.floor(pos)),t=pos-i;
  return "rgb("+stops[i].map((a,k)=>Math.round(a+(stops[i+1][k]-a)*t)).join(",")+")";
}
function selfPoint(a,b,m){
  const start=m.upperWindow[0],scale=(RIGHT-LEFT)/(m.upperWindow[1]-start);
  return [LEFT+((a+b)/2-start)*scale,SELF_TOP+Math.abs(b-a)/2*scale];
}
function selfCellPoints(i,j,m){
  const a=m.upperWindow[0]+i*m.binSize,b=m.lowerWindow[0]+j*m.binSize;
  const ae=Math.min(a+m.binSize,m.upperWindow[1]),be=Math.min(b+m.binSize,m.lowerWindow[1]);
  if(i===j)return [[a,a],[ae,ae],[a,ae]].map(p=>selfPoint(...p,m));
  return [[a,b],[ae,b],[ae,be],[a,be]].map(p=>selfPoint(...p,m));
}
function selfSelected(i,j){return $("selfDirection").value==="lower"?i>=j:i<=j}
function selfBinAt(x,y,m){
  if(x<LEFT||x>RIGHT||y<SELF_TOP||y>SELF_BOTTOM)return null;
  const scale=(m.upperWindow[1]-m.upperWindow[0])/(RIGHT-LEFT),mid=m.upperWindow[0]+(x-LEFT)*scale,d=(y-SELF_TOP)*scale;
  let a=mid-d,b=mid+d;
  if(a<m.upperWindow[0]||b>=m.upperWindow[1])return null;
  if($("selfDirection").value==="lower")[a,b]=[b,a];
  return [Math.floor((a-m.upperWindow[0])/m.binSize),Math.floor((b-m.lowerWindow[0])/m.binSize)];
}
function selfRecord(i,j){return {...matrixEvidenceRecord(selfGrid,i,j),display:"midpoint / separation triangle",direction:$("selfDirection").selectedOptions[0].textContent}}
function selfPolygons(g){
  const out=[];
  for(const c of g.m.cells||[])if(selfSelected(c.i,c.j)&&!g.missingUpper.has(c.i)&&!g.missingLower.has(c.j))out.push({points:selfCellPoints(c.i,c.j,g.m),fill:selfColor(similarityValue(c))});
  const missing=new Set();
  for(const i of g.missingUpper)for(let j=0;j<g.ny;j++)if(selfSelected(i,j))missing.add(i+","+j);
  for(const j of g.missingLower)for(let i=0;i<g.nx;i++)if(selfSelected(i,j))missing.add(i+","+j);
  for(const key of missing){const [i,j]=key.split(",").map(Number);out.push({points:selfCellPoints(i,j,g.m),fill:"#90969c"})}
  return out;
}
function fillPolygon(ctx,points,fill){ctx.beginPath();points.forEach(([x,y],i)=>i?ctx.lineTo(x,y):ctx.moveTo(x,y));ctx.closePath();ctx.fillStyle=fill;ctx.fill()}
function selfLegendCanvas(ctx,m){
  const estimated=matrixIsEstimate(m),y=444;ctx.font="12px Arial";ctx.textBaseline="middle";ctx.fillStyle="#253541";ctx.fillText(estimated?"ModDotPlot estimated ANI":"Local alignment identity",LEFT,y-16);
  for(let i=0;i<200;i++){ctx.fillStyle=selfColor(.8+.2*i/199);ctx.fillRect(LEFT+i,y,1,10)}
  ctx.fillStyle="#253541";ctx.fillText("80%",LEFT,y+23);ctx.fillText("90%",LEFT+88,y+23);ctx.fillText("100%",LEFT+170,y+23);
  for(const [x,fill,text] of [[LEFT+270,"#fff",estimated?"No reported estimate":"No reported alignment"],[LEFT+460,"#90969c","Missing bases / measure"]]){ctx.fillStyle=fill;ctx.fillRect(x,y,13,11);ctx.strokeStyle="#9aa3aa";ctx.strokeRect(x,y,13,11);ctx.fillStyle="#253541";ctx.fillText(text,x+19,y+5)}
}
function selfAnnotationTracks(c,m){
  const svg=$("selfTracks"),w={start:m.upperWindow[0],end:m.upperWindow[1]};svg.replaceChildren();let y=8;
  const groups=new Map();for(const r of c.repeats||[]){const key=r.source||"Unspecified";if(!groups.has(key))groups.set(key,[]);groups.get(key).push(r)}
  if(groups.size){let i=0;for(const [name,records] of groups){drawIntervals(svg,records,w,y,name,["#bf6e89","#659b94","#9a86b0"][i++%3]);y+=22}}
  else {label(svg,LEFT,y+11,Array.isArray(c.repeats)?"Repeat annotations: not supplied or no overlapping records":"Repeat annotations: loading / not supplied");y+=22}
  svgNode(svg,"rect",{x:LEFT,y,width:RIGHT-LEFT,height:14,fill:"#e3e6e8",stroke:"#7f8c93","stroke-width":.5});
  const a=Math.max(w.start,c.start),b=Math.min(w.end,c.end);
  if(b>a){const e=svgNode(svg,"rect",{x:X(w,a),y,width:X(w,b)-X(w,a),height:14,fill:"#687480"});bindRecord(e,{kind:"Centromere candidate",start:c.start,end:c.end,tool:c.tool,source:c.source})}
  label(svg,8,y+11,c.chr);y+=34;axis(svg,w,y,"Native bp");y+=22;
  svg.setAttribute("width",PLOT_W);svg.setAttribute("height",y);svg.setAttribute("viewBox",`0 0 ${PLOT_W} ${y}`);
}
function drawSelfHeatmap(){
  const c=current(),records=(D.matrices||[]).filter(m=>c&&isSelfMatrix(m,c.id));
  options($("selfMatrix"),records,m=>span(...m.upperWindow)+" | "+nf(m.binSize)+" bp",$("selfMatrix").value);
  let m=selfMatrix();const canvas=$("selfHeatmap"),ctx=canvas.getContext("2d");ctx.clearRect(0,0,PLOT_W,SELF_HEIGHT);selfGrid=null;$("selfRetry").hidden=true;
  $("selfFigure").hidden=!m;for(const id of ["selfDirection","selfFull","selfSvg","selfPng","selfTsv"])$(id).disabled=!m;
  if(!m){$("selfStatus").textContent="Self-similarity matrix not computed for this candidate.";$("selfMeta").textContent="";$("selfTracks").replaceChildren();return}
  $("selfDirection").disabled=!!m.selfHalf;
  if(m.selfHalf)$("selfDirection").value=m.selfHalf;
  requestShard(m,true);m=matrixCache.get(m.id)?.value||m;const entry=matrixCache.get(m.id),ready=matrixReady(m);
  const n=Math.ceil((m.upperWindow[1]-m.upperWindow[0])/m.binSize);
  selfGrid={m,nx:n,ny:n,ready,cells:new Map((m.cells||[]).map(c=>[c.i+","+c.j,c])),missingUpper:new Set(m.missingBins?.upper||[]),missingLower:new Set(m.missingBins?.lower||[])};
  selfAnnotationTracks(c,m);ctx.fillStyle="#fff";ctx.fillRect(0,0,PLOT_W,SELF_HEIGHT);
  fillPolygon(ctx,[[LEFT,SELF_TOP],[RIGHT,SELF_TOP],[(LEFT+RIGHT)/2,SELF_BOTTOM]],ready?"#fff":"#90969c");
  if(ready)for(const p of selfPolygons(selfGrid))fillPolygon(ctx,p.points,p.fill);
  selfLegendCanvas(ctx,m);
  for(const id of ["selfSvg","selfPng","selfTsv"])$(id).disabled=!ready;
  $("selfRetry").hidden=entry?.status!=="error";
  const count=(m.cells||[]).filter(c=>selfSelected(c.i,c.j)).length;
  const estimated=matrixIsEstimate(m);
  $("selfStatus").textContent=entry?.status==="loading"?"Loading local self-similarity...":entry?.status==="error"?entry.error:ready?nf(count)+(estimated?" reported estimates (ModDotPlot)":" reported directional cells")+" | "+nf(m.binSize)+" bp bins":"Self-similarity matrix not computed";
  $("selfMeta").textContent=info(m.method)+" | "+span(...m.upperWindow)+" | flanks: "+nf(Math.max(0,c.start-m.upperWindow[0]))+" / "+nf(Math.max(0,m.upperWindow[1]-c.end))+" bp | color scale 80-100%."+(estimated?" | Reporting floor "+m.parameters.reportingFloorPercent+"%; lower half not exported.":" | Values below 80% use the 80% color.");
}
function selfSvg(){
  if(!selfGrid?.ready)return null;
  const top=$("selfTracks"),offset=+top.getAttribute("height"),svg=document.createElementNS(ns,"svg");
  svg.setAttribute("xmlns",ns);svg.setAttribute("width",PLOT_W);svg.setAttribute("height",offset+SELF_HEIGHT);svg.setAttribute("viewBox",`0 0 ${PLOT_W} ${offset+SELF_HEIGHT}`);svg.setAttribute("font-family","Arial,Helvetica,sans-serif");svg.setAttribute("font-size","12");
  svgNode(svg,"title",{},"Local self-similarity: "+loc(current()));
  svgNode(svg,"desc",{},info({matrixId:selfGrid.m.id,method:selfGrid.m.method,parameters:selfGrid.m.parameters,source:selfGrid.m.source,window:selfGrid.m.upperWindow,binSize:selfGrid.m.binSize,direction:$("selfDirection").value,projection:"x=(a+b)/2, depth=abs(b-a)/2",colorRange:[.8,1],belowRange:"clamped for display only",noAlignment:"white",missing:"gray",symmetrized:false,diagonal:"reported cells only"}));
  svgNode(svg,"rect",{width:PLOT_W,height:offset+SELF_HEIGHT,fill:"#fff"});
  const tracks=svgNode(svg,"g");for(const e of top.children)tracks.append(e.cloneNode(true));
  for(const e of tracks.querySelectorAll(".record")){e.removeAttribute("tabindex");e.removeAttribute("role")}
  const g=svgNode(svg,"g",{transform:`translate(0 ${offset})`});
  for(const p of selfPolygons(selfGrid))svgNode(g,"polygon",{points:p.points.map(p=>p.join(",")).join(" "),fill:p.fill});
  const estimated=matrixIsEstimate(selfGrid.m);
  label(g,LEFT,428,estimated?"ModDotPlot estimated ANI":"Local alignment identity");
  for(let i=0;i<200;i++)svgNode(g,"rect",{x:LEFT+i,y:444,width:1,height:10,fill:selfColor(.8+.2*i/199)});
  for(const [x,text] of [[LEFT,"80%"],[LEFT+88,"90%"],[LEFT+170,"100%"]])label(g,x,472,text);
  for(const [x,fill,text] of [[LEFT+270,"#fff",estimated?"No reported estimate":"No reported alignment"],[LEFT+460,"#90969c","Missing bases / measure"]]){svgNode(g,"rect",{x,y:444,width:13,height:11,fill,stroke:"#9aa3aa"});label(g,x+19,455,text)}
  return new XMLSerializer().serializeToString(svg);
}
function selfPointer(e,pin){
  if(!selfGrid)return;const r=$("selfHeatmap").getBoundingClientRect(),p=selfBinAt((e.clientX-r.left)/r.width*PLOT_W,(e.clientY-r.top)/r.height*SELF_HEIGHT,selfGrid.m);
  if(p){state.selfI=p[0];state.selfJ=p[1];inspect(selfRecord(...p),pin)}
}
$("selfMatrix").onchange=()=>{clearInspector();drawSelfHeatmap()};$("selfDirection").onchange=()=>{clearInspector();state.selfI=state.selfJ=0;drawSelfHeatmap()};
$("selfRetry").onclick=()=>{requestShard(selfMatrix(),true,true);drawSelfHeatmap()};
$("selfFull").onclick=()=>{if(selfMatrix()){$("matrix").value=selfMatrix().id;switchTab("similarity")}};
$("selfSvg").onclick=()=>{const svg=selfSvg();if(svg)download(svg,"image/svg+xml;charset=utf-8","centromere_self_similarity.svg")};
$("selfTsv").onclick=()=>{if(selfGrid?.ready)download(tsv(selfGrid.m.cells.filter(c=>selfSelected(c.i,c.j)).map(c=>selfRecord(c.i,c.j)),["matrix","i","j","upper","lower","identity","identityPercent","estimatedIdentity","estimatedIdentityPercent","status","method"]),"text/tab-separated-values;charset=utf-8","centromere_self_similarity.tsv")};
$("selfPng").onclick=async()=>{const text=selfSvg();if(!text)return;const url=URL.createObjectURL(new Blob([text],{type:"image/svg+xml"})),image=new Image();try{await new Promise((ok,no)=>{image.onload=ok;image.onerror=no;image.src=url});const c=document.createElement("canvas");c.width=PLOT_W*2;c.height=(+$("selfTracks").getAttribute("height")+SELF_HEIGHT)*2;c.getContext("2d").drawImage(image,0,0,c.width,c.height);const blob=await new Promise(ok=>c.toBlob(ok,"image/png"));if(!blob)throw Error("PNG encoding failed");download(blob,"image/png","centromere_self_similarity.png")}catch(error){$("selfStatus").textContent="PNG export failed: "+error.message}finally{URL.revokeObjectURL(url)}};
$("selfHeatmap").onpointermove=e=>selfPointer(e,false);$("selfHeatmap").onclick=e=>{$("selfHeatmap").focus();selfPointer(e,true)};
$("selfHeatmap").onfocus=()=>{if(selfGrid)inspect(selfRecord(state.selfI||0,state.selfJ||0))};
$("selfHeatmap").onkeydown=e=>{
  if(!selfGrid)return;let i=state.selfI||0,j=state.selfJ||0;const move={ArrowLeft:[-1,0],ArrowRight:[1,0],ArrowUp:[0,-1],ArrowDown:[0,1]}[e.key];
  if(move){e.preventDefault();i=Math.max(0,Math.min(selfGrid.nx-1,i+move[0]));j=Math.max(0,Math.min(selfGrid.ny-1,j+move[1]));if(!selfSelected(i,j))return;state.selfI=i;state.selfJ=j;inspect(selfRecord(i,j),true)}
  if(e.key==="Enter"||e.key===" "){e.preventDefault();inspect(selfRecord(i,j),true)}if(e.key==="Escape")clearInspector();
};
'''
