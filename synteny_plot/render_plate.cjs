// Compose the actual compact viewer vectors; do not recompute ribbon geometry.
const {chromium} = require("playwright");
const fs = require("node:fs/promises");
const {join, resolve, dirname} = require("node:path");
const {pathToFileURL} = require("node:url");
const assert = require("node:assert/strict");
const {createHash} = require("node:crypto");

const esc = s => String(s).replace(/[&<>"']/g, x => ({"&":"&amp;","<":"&lt;",">":"&gt;",'"':"&quot;","'":"&#39;"})[x]);
const text = (x,y,s,size,weight=400) => `<text x="${x}" y="${y}" font-size="${size}" font-weight="${weight}">${esc(s)}</text>`;
function scoreBinStart(label) {
  if (/^No score$/i.test(label.trim())) return Infinity;
  const match=label.trim().match(/^[[(]\s*([+-]?(?:\d+(?:\.\d*)?|\.\d+))\s*,\s*[+-]?(?:\d+(?:\.\d*)?|\.\d+)\s*[)\]]$/)
    || label.trim().match(/^([+-]?(?:\d+(?:\.\d*)?|\.\d+))\s*\(reported\)$/i);
  return match ? Number(match[1]) : null;
}
async function collect(page, root, panel) {
  const manifest=resolve(root,panel.manifest), spec=JSON.parse(await fs.readFile(manifest,"utf8"));
  for (const rec of [...(spec.tracks||[]),...(spec.events||[])]) {
    const file=resolve(dirname(manifest),rec.path);
    assert((await fs.stat(file)).isFile(),file+" is not a regular file");
  }
  const inputs=new Map(panel.inputs.map(p=>[JSON.stringify([p.upper,p.lower]),p]));
  const declared=new Map((spec.pairs||[]).map(p=>[JSON.stringify([p.upper,p.lower]),p]));
  const boundaries=spec.rows.slice(1).map((r,i)=>JSON.stringify([spec.rows[i].id,r.id]));
  assert.deepEqual([...inputs.keys()],boundaries,"Pair audit does not match the manifest rows");
  for (const key of boundaries) {
    const p=declared.get(key), pair=inputs.get(key);
    assert.equal(pair.status,p?.skip?"not_compared":p?.paf?"compared":"events_only",key);
    assert.equal("paf" in pair,!!p?.paf,"PAF declaration mismatch: "+key);
    if (!p?.paf) continue;
    const path=await fs.realpath(resolve(dirname(manifest),p.paf));
    assert.equal(await fs.realpath(resolve(root,pair.paf)),path,"PAF source mismatch: "+key);
    assert.equal(createHash("sha256").update(await fs.readFile(path)).digest("hex"),pair.sha256,"PAF SHA-256 mismatch: "+path);
  }
  await page.goto(pathToFileURL(join(root,panel.viewer)).href);
  await page.waitForSelector('#plot[data-layout="compact"] .scale-bar');
  const frame = await page.evaluate(() => {
    const svg = document.querySelector("#plot"), payload = JSON.parse(document.querySelector("#payload").textContent);
    const scale = svg.querySelector("path.scale-bar"), scaleLabel = scale.nextElementSibling;
    const keyX = scale.getBBox().x;
    const native = [...svg.children];
    const strips = [...svg.querySelectorAll(".region-strip")];
    const bottom = Math.max(...strips.map(n => n.getBBox().y+n.getBBox().height));
    // The compact exporter places its key strictly to the right of all data rails.
    const art = native.filter(n => n.tagName !== "title" && n !== native.find(v=>v.tagName==="rect") &&
      n.getBBox().x < keyX-1);
    const entries = [];
    let section;
    for (const n of native) {
      if (n === scale) break;
      if (n.tagName !== "text" || Number(n.getAttribute("x")) < keyX-1) continue;
      if (n.getAttribute("font-weight")==="bold") { section=n.textContent; continue; }
      const mark=n.previousElementSibling;
      if (!section || section==="Annotation tracks" || !mark || !["rect","path"].includes(mark.tagName)) continue;
      const ink = mark.getAttribute("fill")==="none" ? mark.getAttribute("stroke") : mark.getAttribute("fill");
      entries.push({section, label:n.textContent, ink, line:mark.tagName==="path"});
    }
    return {art:art.map(n=>n.outerHTML).join(""), w:Math.ceil(keyX), h:Math.ceil(bottom+10),
      railX:strips[0].getBBox().x,
      bar:scale.outerHTML+scaleLabel.outerHTML, bx:keyX, by:Number(scaleLabel.getAttribute("y")),
      entries, tracks:(payload.tracks||[]).map(t=>({name:t.name,items:t.items.map(v=>[v.color,v.label])})),
      intervals:payload.rows.map(r=>[r.id,r.chrom,r.start,r.end]),
      paf:svg.querySelectorAll(".paf-bands").length,
      events:svg.querySelectorAll(".event-bands").length, skipped:svg.querySelectorAll(".comparison-status").length,
      paths:svg.querySelectorAll(".annotation-bands").length};
  });
  assert(Number.isFinite(frame.bx), "Missing native scale bar");
  assert.deepEqual(frame.intervals,spec.rows.map(r=>[r.id,r.chrom,r.start,r.end]),"Viewer source windows do not match manifest");
  assert.equal(Boolean(frame.paf),panel.inputs.some(v=>v.ribbons>0),"PAF layer disagrees with audit");
  assert.equal(frame.skipped, panel.inputs.filter(p=>p.status==="not_compared").length);
  return {...panel,...frame};
}

function assemble(frames,index) {
  const gap=12, pad=6, top=25;
  let x=pad;
  const parts=[], notes=[], keys=new Map(), tracks=new Map();
  for (const f of frames) {
    parts.push(`<g class="panel" data-panel="${esc(f.id)}" transform="translate(${x} ${top})">
      <title>${esc(f.title)}</title>${text(0,-6,f.id,19,700)}${text(23,-6,f.title,15,600)}
      <g class="native-art">${f.art}</g><g transform="translate(${f.railX-f.bx} ${f.h+24-f.by})">${f.bar}</g></g>`);
    for (const entry of f.entries) keys.set([entry.section,entry.ink,entry.label].join("|"),entry);
    for (const t of f.tracks) {
      if(!tracks.has(t.name)) tracks.set(t.name,new Map());
      const colors=tracks.get(t.name);
      for(const [ink,label] of t.items) {
        if(!colors.has(ink)) colors.set(ink,new Set());
        colors.get(ink).add(label);
      }
    }
    notes.push(f.h+24);
    x+=f.w+gap;
  }
  const keyW=Math.round(.5*frames.reduce((s,f)=>s+f.w,0)/frames.length);
  const legend=[],titles=index.legendTitles||{};
  let y=13;
  function lines(s,left=0,size=13,weight=400) {
    const cap=Math.max(12,Math.floor((keyW-left-12)/(size*.66)));
    let line="";
    for(let word of String(s).split(/\s+/)) {
      if(line && line.length+word.length+1>cap) {legend.push(text(left,y,line,size,weight));y+=16;line="";}
      while(word.length>cap){legend.push(text(left,y,word.slice(0,cap),size,weight));y+=16;word=word.slice(cap);}
      line+=(line?" ":"")+word;
    }
    if(line){legend.push(text(left,y,line,size,weight));y+=16;}
  }
  function swatch(ink,label,line=false) {
    legend.push(line ? `<path d="M0 ${y-4}h14" stroke="${esc(ink)}" stroke-width="2"/>` :
      `<rect y="${y-10}" width="14" height="9" fill="${esc(ink)}" stroke="#777" stroke-width=".5"/>`);
    lines(label,20);
  }
  for(const name of new Set([...keys.values()].map(v=>v.section))) {
    lines(titles[name]||name,0,14,600);
    for(const v of keys.values()) if(v.section===name) swatch(v.ink,v.label,v.line);
    y+=7;
  }
  if([...tracks.values()].some(t=>t.size)) lines(titles["Annotation tracks"]||"Annotation tracks",0,14,600);
  for(const [name,colors] of tracks) {
    if(!colors.size) continue;
    if(colors.size===1) {swatch([...colors.keys()][0],name);continue;}
    lines(name);
    const bins=[...colors].map(([ink,labels])=>({ink,labels:[...labels],values:[...labels].map(s=>
      /^GC ([\d.]+)%$/.test(s)?Number(s.slice(3,-1)):NaN)}));
    const scores=bins.flatMap(b=>b.labels.map(label=>({ink:b.ink,label,start:scoreBinStart(label)})));
    if(scores.every(s=>s.start!==null)) {
      for(const s of scores.sort((a,b)=>a.start-b.start)) swatch(s.ink,s.label);
      y+=3;
      continue;
    }
    const gc=bins.every(b=>b.values.every(Number.isFinite));
    if(gc||bins.length>12) {
      if(gc) bins.sort((a,b)=>Math.min(...a.values)-Math.min(...b.values));
      const w=Math.min(20,(keyW-20)/bins.length);
      for(const [i,v] of bins.entries()) legend.push(`<rect x="${i*w}" y="${y-9}" width="${w}" height="8" fill="${esc(v.ink)}"/>`);
      y+=12;
      if(gc) lines(`${Math.min(...bins[0].values)}–${Math.max(...bins.map(b=>Math.max(...b.values)))}% GC observed`,0,12);
    } else for(const b of bins) swatch(b.ink,b.labels.length>6 ? `${b.labels.length} labels` : b.labels.join(" / "));
    y+=3;
  }
  const width=x+(legend.length?keyW:-gap)+pad;
  const h=Math.ceil(Math.max(top+Math.max(...notes),22+y)+8);
  return `<svg xmlns="http://www.w3.org/2000/svg" id="plate" role="img" width="${width}" height="${h}"
    viewBox="0 0 ${width} ${h}" font-family="Arial, Helvetica, sans-serif" fill="#232629">
    <title>${esc(index.title)}</title><desc>${esc([index.description,index.sourceNote].filter(Boolean).join(" "))}</desc>
    <rect width="100%" height="100%" fill="white"/>${parts.join("")}
    ${legend.length?`<g class="shared-key" data-width="${keyW}" transform="translate(${x} 22)">${legend.join("")}</g>`:""}</svg>`;
}

async function main(){
  const root=resolve(process.argv[2]);
  const index=JSON.parse(await fs.readFile(join(root,"plate.json"),"utf8"));
  if ("source" in index) {
    const source=resolve(root,index.source);
    assert((await fs.stat(source)).isFile(),source+" is not a regular file");
  }
  assert.equal(index.panels.length,3,"This layout requires exactly three panel manifests");
  const defaultMac="/Applications/Google Chrome.app/Contents/MacOS/Google Chrome";
  const browser=await chromium.launch({headless:true,executablePath:process.env.CHROME||
    (process.platform==="darwin" ? defaultMac : undefined)});
  try {
    const page=await browser.newPage({viewport:{width:620,height:800}}), errors=[];
    page.on("pageerror",e=>errors.push(e.message));
    const frames=[];
    for(const panel of index.panels) frames.push(await collect(page,root,panel));
    const svg=assemble(frames,index);
    const legends=frames.map(f=>`<a href="${esc(f.viewer)}">${esc(f.id)} · ${esc(f.title)}</a>`).join("");
    const html=`<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
    <title>${esc(index.title)}</title><style>*{box-sizing:border-box}body{margin:0;font:14px/1.5 system-ui,sans-serif;color:#283034}
    main{margin:auto;max-width:1640px;padding:12px}figure{margin:0;overflow-x:auto}#plate{display:block;width:100%;height:auto;min-width:990px}
    nav{display:flex;gap:16px;align-items:center;flex-wrap:wrap;padding:10px 8px;border-top:1px solid #ccc}a{color:#17655d}
    p{margin:0 8px 12px;color:#45565a}</style><main><figure>${svg}</figure>
    ${index.sourceNote ? `<p>${esc(index.sourceNote)}</p>` : ""}
    <nav aria-label="Plate files"><a download="plate.svg" href="data:image/svg+xml;base64,${Buffer.from(svg+"\n").toString("base64")}">Download SVG</a>${legends}<a href="plate.json">Input manifest</a></nav></main></html>`;
    await fs.writeFile(join(root,"plate.svg"),svg+"\n");
    await fs.writeFile(join(root,"plate.html"),html);
    await page.setViewportSize({width:1440,height:850});
    await page.goto(pathToFileURL(join(root,"plate.html")).href);
    assert.equal(await page.locator("svg").count(),1);
    assert.equal(await page.locator("g.panel").count(),3);
    const nativeCounts=await page.locator(".panel").evaluateAll(nodes=>nodes.map(n=>({
      paf:n.querySelectorAll(".paf-bands").length,events:n.querySelectorAll(".event-bands").length,
      annotations:n.querySelectorAll(".annotation-bands").length,skips:n.querySelectorAll(".comparison-status").length})));
    frames.forEach((f,i)=>assert.deepEqual(nativeCounts[i],{paf:f.paf,events:f.events,annotations:f.paths,skips:f.skipped}));
    const layout=await page.evaluate(()=>{
      const plate=document.querySelector("#plate"), panels=[...plate.querySelectorAll("g.panel")];
      const rect=plate.querySelector(".shared-key")?.getBoundingClientRect();
      const edge=Math.max(...panels.map(n=>n.getBoundingClientRect().right));
      return {keyRight:!rect||rect.left>=edge-1, keyFits:!rect||rect.right<=plate.getBoundingClientRect().right+1,
        scales:panels.map(n=>n.querySelectorAll(".scale-bar").length)};
    });
    assert.deepEqual(layout,{keyRight:true,keyFits:true,scales:[1,1,1]});
    const standalone=await fs.readFile(join(root,"plate.svg"),"utf8");
    assert.equal(await page.locator("#plate").evaluate(s=>new DOMParser()
      .parseFromString(s.outerHTML,"image/svg+xml").querySelector("parsererror")===null),true);
    const [download]=await Promise.all([page.waitForEvent("download"),page.getByText("Download SVG",{exact:true}).click()]);
    const exported=await fs.readFile(await download.path(),"utf8");
    assert.equal(exported,standalone);
    await page.locator("#plate").screenshot({path:join(root,"preview.png")});
    await page.setViewportSize({width:390,height:780});
    assert(await page.evaluate(()=>document.documentElement.scrollWidth<=innerWidth+1 && document.querySelector("figure").scrollWidth>innerWidth));
    assert.deepEqual(errors,[]);
    await fs.writeFile(join(root,"render_audit.json"),JSON.stringify({nativeCounts,layout,errors,download:"byte-identical",
      view:"shared compact DOM, one SVG",mobile:"horizontal figure scroll; no page overflow"},null,2)+"\n");
    console.log(join(root,"plate.html"));
  } finally {await browser.close();}
}
main().catch(e=>{console.error(e);process.exitCode=1});
