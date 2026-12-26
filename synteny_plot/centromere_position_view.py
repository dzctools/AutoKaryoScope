"""Chromosome-wide repeat coverage and independent candidate comparison."""

MARKUP = r'''<section class="band" id="positionAudit" hidden><div class="tools"><h2>Candidate position check</h2><label>Span <select id="positionSpan"><option value="chromosome">Chromosome</option><option value="local">Candidate neighborhood</option></select></label><span id="positionSummary" class="fine"></span></div><div class="scroll"><svg id="positionPlot" xmlns="http://www.w3.org/2000/svg" aria-label="Whole-chromosome TRF union coverage and candidate positions"></svg></div><details><summary>Position evidence and thresholds</summary><pre id="positionEvidence"></pre></details></section>'''

SCRIPT = r'''
function positionComparison(r,c){
  const comparisons=r.comparison||[];
  const named=comparisons.filter(x=>x.referenceId!=null&&x.referenceId===c.id);
  const same=x=>x.referenceStart===c.start&&x.referenceEnd===c.end;
  // Do not fall back to another reference if an identifier contradicts its interval.
  const matches=named.length?named.filter(same):comparisons.filter(x=>x.referenceId==null&&same(x));
  return matches.length===1?matches[0]:null;
}
function drawPositionAudit(){
  const c=current(),r=(D.positionAudits||[]).find(x=>c&&x.species===c.species&&x.chr===c.chr),svg=$("positionPlot");
  $("positionAudit").hidden=!r;svg.replaceChildren();if(!r)return;
  const refs=candidates.filter(x=>x.species===c.species&&x.chr===c.chr&&x.tool!=="trf-density");
  let w={start:0,end:r.length};if($("positionSpan").value==="local"){const points=[c.start,c.end,...refs.flatMap(x=>[x.start,x.end]),...(r.candidate?[r.candidate.start,r.candidate.end]:[])];w={start:Math.max(0,Math.min(...points)-500000),end:Math.min(r.length,Math.max(...points)+500000)}}
  axis(svg,w,16,"Native bp");label(svg,8,57,"TRF union coverage");
  label(svg,LEFT-10,49,"100%",{"text-anchor":"end","font-size":10});label(svg,LEFT-10,95,"0%",{"text-anchor":"end","font-size":10});
  const base=94,height=45,bins=(r.coverageBins||[]).filter(b=>b[1]>w.start&&b[0]<w.end);let d=`M${LEFT} ${base}`;
  for(const [a,b,u] of bins)d+=` L${X(w,Math.max(a,w.start))} ${base-u*height} L${X(w,Math.min(b,w.end))} ${base-u*height}`;
  d+=` L${RIGHT} ${base} Z`;svgNode(svg,"path",{d,fill:"#6caaa2"});svgNode(svg,"line",{x1:LEFT,x2:RIGHT,y1:base,y2:base,stroke:"#cbd5df"});
  const hit=svgNode(svg,"rect",{x:LEFT,y:45,width:RIGHT-LEFT,height:49,fill:"transparent",tabindex:0,role:"img","aria-label":"TRF union coverage, 0 to 100 percent"});
  const show=e=>{const rect=svg.getBoundingClientRect(),x=(e.clientX-rect.left)/rect.width*PLOT_W,bp=w.start+(x-LEFT)/(RIGHT-LEFT)*(w.end-w.start),b=bins.find(b=>b[0]<=bp&&bp<b[1]);if(b)inspect({kind:"TRF union coverage",species:c.species,chr:c.chr,start:b[0],end:b[1],density:b[2],recordDensity:b[3],definition:"Union bases / bin length; summed-record density may exceed 1"})};hit.addEventListener("pointermove",show);
  const rows=[["EasyCen / other",refs,"#966995"],["TRF-density union",r.candidate?[{...r.candidate,id:r.candidateId,tool:"trf-density"}]:[],"#17887f"],["Original TRF sum",r.legacy?[r.legacy]:[],"#8e969d"]];
  rows.forEach(([name,regions,color],index)=>{const y=111+index*25;label(svg,8,y+11,name);svgNode(svg,"line",{x1:LEFT,x2:RIGHT,y1:y+7,y2:y+7,stroke:"#e3e7e9"});for(const region of regions){const a=Math.max(w.start,region.start),b=Math.min(w.end,region.end);if(b<=a)continue;const e=svgNode(svg,"rect",{x:X(w,a),y,width:Math.max(1,X(w,b)-X(w,a)),height:13,fill:color,stroke:region.id===c.id?"#1f2f3d":"none","stroke-width":2});bindRecord(e,{kind:name,chr:c.chr,...region,evidence:"Repeat-enrichment candidates, not functional centromere validation"});if(region.id&&byId.has(region.id)){e.addEventListener("click",()=>setCandidate(region.id));e.addEventListener("keydown",event=>{if(event.key==="Enter")setCandidate(region.id)})}}});
  svg.setAttribute("width",PLOT_W);svg.setAttribute("height",190);svg.setAttribute("viewBox",`0 0 ${PLOT_W} 190`);
  const cmp=positionComparison(r,c);
  $("positionSummary").textContent=r.candidate?(cmp?"Overlap "+nf(cmp.overlapBp)+" bp | IoU "+nf(cmp.intersectionOverUnion*100)+"%":"Repeat-enrichment candidate | No unique matching reference") : "No TRF support";
  if(r.touchesChromosomeEnd)$("positionSummary").textContent+=" | TRF peak touches chromosome end";
  $("positionEvidence").textContent=info({method:r.method,parameters:r.parameters,status:r.status,recordCount:r.recordCount,totalUnionBp:r.totalUnionBp,totalRecordBp:r.totalRecordBp,candidate:r.candidate,repeatComposition:r.repeatComposition,touchesChromosomeEnd:r.touchesChromosomeEnd,legacy:r.legacy,comparison:r.comparison,interpretation:r.interpretation});
}
$("positionSpan").onchange=drawPositionAudit;
'''
