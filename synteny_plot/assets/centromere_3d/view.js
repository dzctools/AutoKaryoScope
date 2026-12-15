/* Native-coordinate schematic. All evidence objects keep their supplied fields. */
const centromere3D = (() => {
  const LIMIT = 20000, FALLBACK_LIMIT = 2500, PAGE_SIZE = 40;
  const palette = ['#087f8c', '#c75c75', '#577c38', '#ad7227', '#3875ad', '#8e6085'];
  let V, renderer, scene, camera, controls, group, observer, loading, highlight;
  let active = false, failed = '', frame = 0, frames = 0, page = 0, selection = null;
  let model = null, renderedModel = null, drawable = [], meshes = [], labels = [], tableRecords = [], lastCandidate;
  let mode = 'rotate', pointer = null, moved = false, pendingFit = true;
  const enabled = new Map();
  const area = $('three-stage'), canvas = $('three-canvas');
  const smallScreen=matchMedia('(max-width:600px)');
  $('three-layer-options').open=!smallScreen.matches;
  smallScreen.addEventListener('change',event=>{$('three-layer-options').open=!event.matches;});
  const finiteInterval = (a,b) => Number.isSafeInteger(a) && Number.isSafeInteger(b) && a >= 0 && b > a;
  const text = (id,value) => { $(id).textContent = value; };
  const value = x => x == null || x === '' ? 'Not reported' : String(x);
  const same = (a,b) => a && b && a.candidate === b.candidate && a.partner === b.partner && a.pair === b.pair && a.loadState === b.loadState;
  const selectedPair = () => (D.comparisons || []).find(p => p.id === $('three-partner').value);

  function choices(c) {
    const previous = $('three-partner').value, changed = lastCandidate !== c?.id;
    const pairs = (D.comparisons || []).filter(p => p.upperId === c?.id || p.lowerId === c?.id);
    const select = $('three-partner');
    select.replaceChildren(new Option('Candidate only', ''));
    for (const p of pairs) {
      const other = byId.get(p.upperId === c.id ? p.lowerId : p.upperId);
      select.add(new Option(value(other?.species) + ' / ' + value(other?.chr) + ' | ' + p.id, p.id));
    }
    select.value = pairs.some(p => p.id === previous) && !changed ? previous : changed && pairs.length ? pairs[0].id : '';
    select.disabled = !pairs.length;
    if (changed) { lastCandidate = c?.id; pendingFit = true; selection = null; page = 0; $('three-search').value = ''; }
  }

  function collect(c, pair, partner) {
    const loci = [c, ...(partner ? [partner] : [])].filter(Boolean);
    const result = {candidate:c, partner, pair, loci:[], records:[], categories:new Map(), missing:[], height:0};
    let y = 0, repeatColor = 0;
    const maxSpan = Math.max(1, ...loci.map(l => windowOf(l).end - windowOf(l).start));
    function category(key, label, color) {
      if (!result.categories.has(key)) result.categories.set(key, {key,label,color,count:0});
      return result.categories.get(key);
    }
    function push(record, cat, locus, start, end, lane, extra = {}) {
      if (!finiteInterval(start,end)) return;
      const w = locus.window, a = Math.max(start,w.start), b = Math.min(end,w.end);
      if (b <= a) return;
      const id = result.records.length;
      const item = {id, record, category:cat.key, color:cat.color, locus, start, end,
        x0:(a-w.start)/maxSpan*100-50, x1:(b-w.start)/maxSpan*100-50, y:lane, z:0, ...extra};
      result.records.push(item); cat.count++;
    }
    for (const [i,l] of loci.entries()) {
      const w = windowOf(l), label = String.fromCharCode(65+i);
      const locus = {id:l.id, species:l.species, chr:l.chr, window:w, label, top:y,
        endX:(w.end-w.start)/maxSpan*100-50, lanes:[]};
      result.loci.push(locus);
      push({kind:'Predicted candidate',candidateId:l.id,species:l.species,chr:l.chr,
        start:l.start,end:l.end,tool:l.tool,source:l.source,source_line:l.source_line,
        status:'Prediction; activity not established'}, category('candidate','Candidate','#7560a3'),locus,l.start,l.end,y);
      locus.lanes.push({name:'Candidate',y}); y -= 2.8;
      const sources = new Map();
      for (const r of l.repeats || []) {
        const source = value(r.source);
        if (!sources.has(source)) sources.set(source,[]);
        sources.get(source).push(r);
      }
      for (const [source,records] of sources) {
        const color = /TRF/i.test(source) ? palette[0] : /known/i.test(source) ? palette[1] : /novo/i.test(source) ? palette[2] : palette[repeatColor++ % palette.length];
        locus.lanes.push({name:source,y});
        // Preserve duplicates. Depth only separates overlapping annotation records.
        const ends = [];
        for (const [index,r] of records.map((r,index)=>[index,r]).sort((a,b)=>a[1].start-b[1].start || a[0]-b[0])) {
          let layer = ends.findIndex(end=>end<=r.start);
          if (layer < 0) layer = Math.min(ends.length,7);
          ends[layer] = Math.max(ends[layer]||0,r.end);
          const type = value(r.type);
          const cat = category(JSON.stringify(['repeat',source,type]), source+' / '+type, color);
          push({...r,kind:'Repeat annotation',candidateId:l.id,species:l.species,chr:l.chr,
            annotationIndex:index,annotationSources:(l.sources||[]).filter(s=>s.name===r.source)},
          cat,locus,r.start,r.end,y,{z:Math.min(layer,7)*0.13});
        }
        y -= 2.8;
      }
      for (const track of l.tracks || []) {
        const key=JSON.stringify(['track',track.name]);
        if(!enabled.has(key))enabled.set(key,false);
        const cat=category(key,'Track / '+value(track.name),'#577c38');
        if(enabled.get(key))locus.lanes.push({name:value(track.name),y});
        for (const r of track.items || []) push({...r,kind:'Supplied annotation track',
          track:track.name,candidateId:l.id,species:l.species,chr:l.chr,trackSource:track.source,
          displayEncoding:'Record span only; bar height does not encode a quantitative value'},
        cat,locus,r.start,r.end,y,{color:/^#[0-9a-f]{6}$/i.test(r.color||'')?r.color:cat.color});
        if(enabled.get(key))y -= 2.8;
      }
      const status = candidateCache.get(l.id);
      if (status?.status === 'loading') result.missing.push(label+': annotations loading');
      else if (status?.status === 'error') result.missing.push(label+': '+status.error);
      else if (!l.repeats?.length) result.missing.push(label+': '+(repeatAvailable(l) ? 'supplied annotations: 0 records' : 'annotation intervals not reported (not zero)'));
      for (const source of l.sources || []) if (!supplied(source)) result.missing.push(label+': '+value(source.name)+' '+value(source.status));
      locus.bottom = y + 1.2; y -= 6;
    }
    if (pair) {
      const upper = result.loci.find(l=>l.id === pair.upperId), lower = pair.upperId===pair.lowerId ? result.loci[1] : result.loci.find(l=>l.id === pair.lowerId);
      for (const [linkIndex,l] of (pair.links || []).entries()) {
        if (!upper || !lower || !finiteInterval(l.us,l.ue) || !finiteInterval(l.ls,l.le)) continue;
        const ua = Math.max(l.us,upper.window.start), ub = Math.min(l.ue,upper.window.end);
        const la = Math.max(l.ls,lower.window.start), lb = Math.min(l.le,lower.window.end);
        if (ub <= ua || lb <= la) continue;
        const cat = category('paf:'+l.strand,'PAF '+l.strand,l.strand === '-' ? '#bb762c' : '#718894');
        const x = (n,loc) => (n-loc.window.start)/maxSpan*100-50;
        const record = {...l,kind:'PAF envelope',comparisonId:pair.id,linkIndex,
          upper:{...pair.upper,start:l.us,end:l.ue},lower:{...pair.lower,start:l.ls,end:l.le},
          comparisonSource:pair.source,method:pair.method,
          interpretation:'Alignment envelope, not repeat-copy orthology or spatial distance'};
        result.records.push({id:result.records.length,record,category:cat.key,color:cat.color,
          locus:upper,start:l.us,end:l.ue,x0:x(ua,upper),x1:x(ub,upper),y:upper.top,z:-1.1,
          ribbon:{x0:x(l.strand === '-' ? lb : la,lower),x1:x(l.strand === '-' ? la : lb,lower),y:lower.top}});
        cat.count++;
      }
      if (!pair.links?.length) result.missing.push('PAF: no envelopes supplied (not zero similarity)');
    } else result.missing.push('PAF: no pair selected');
    result.height = Math.max(10,-y-4);
    return result;
  }

  function filterRecords() {
    const query = $('three-search').value.trim().toLowerCase();
    return (model?.records || []).filter(r=>enabled.get(r.category)!==false && (!query ||
      [r.record.kind,r.record.name,r.record.track,r.record.value,r.record.score,r.record.type,r.record.family,r.record.source,r.record.chr,
        r.record.source_line,r.start,r.end].map(value).join(' ').toLowerCase().includes(query)));
  }
  function renderRecords(limit) {
    const records=filterRecords();
    const priority=r=>r.record.kind==='Predicted candidate'?0:r.ribbon?1:2;
    return records.sort((a,b)=>priority(a)-priority(b)||a.id-b.id).slice(0,limit);
  }
  function filters() {
    $('three-layers').replaceChildren();$('three-track-layers').replaceChildren();
    for (const cat of model.categories.values()) {
      const supplemental=cat.key.startsWith('["track",');
      const label = node('label',{},null,$(supplemental?'three-track-layers':'three-layers'));
      const input = node('input',{type:'checkbox','data-category':cat.key},null,label);
      input.checked = enabled.get(cat.key)!==false;
      const swatch = node('i',{'aria-hidden':'true'},null,label); swatch.style.background = cat.color;
      node('span',{},cat.label+' ('+nf(cat.count)+')',label);
      input.onchange = () => { enabled.set(cat.key,input.checked); page=0; selection=null; clearInspector();
        if(supplemental){model=null;pendingFit=true;update();}else rebuild(); };
    }
    $('three-other-tracks').hidden=!$('three-track-layers').childElementCount;
    $('three-track-note').hidden=![...model.categories.keys()].some(k=>k.startsWith('["track",')&&enabled.get(k));
  }
  function selectRecord(item) {
    if (!item) return;
    selection = item.id;
    inspect({...item.record,displayWindow:{...item.locus.window},
      coordinateSystem:'0-based, half-open',layout:'Coordinate schematic; arbitrary layer separation'},true);
    text('three-selection',value(item.record.kind)+' | '+value(item.record.name || item.record.chr || item.record.upper?.chr)+
      ' '+span(item.start,item.end)+' | '+value(item.record.source || item.record.comparisonSource || item.record.trackSource)+
      (item.record.source_line == null ? '' : ':'+item.record.source_line));
    table();markSelection();schedule();
  }
  function table() {
    tableRecords = filterRecords();
    page = Math.max(0,Math.min(page,Math.ceil(tableRecords.length/PAGE_SIZE)-1));
    const body = tableHead($('three-record-table'),['Record','Native interval','Source']);
    for (const r of tableRecords.slice(page*PAGE_SIZE,(page+1)*PAGE_SIZE)) {
      const row = node('tr',{'aria-selected':String(selection===r.id)},null,body);
      const cell = node('td',{},null,row);
      const button = node('button',{'data-evidence-id':r.id},value(r.record.name || r.record.kind),cell);
      button.onclick=()=>selectRecord(r);
      const coordinates = r.ribbon ? value(r.record.upper.chr)+' '+span(r.start,r.end)+' / '+value(r.record.lower.chr)+' '+span(r.record.lower.start,r.record.lower.end) : value(r.record.chr)+' '+span(r.start,r.end);
      node('td',{},coordinates,row);
      node('td',{},value(r.record.source || r.record.comparisonSource || r.record.trackSource)+(r.record.source_line==null?'':':'+r.record.source_line),row);
    }
    text('three-page',(page+1)+' / '+Math.max(1,Math.ceil(tableRecords.length/PAGE_SIZE)));
    text('three-record-count',nf(tableRecords.length)+' records');
    $('three-prev').disabled=page===0; $('three-next').disabled=(page+1)*PAGE_SIZE>=tableRecords.length;
    $('three-tsv').disabled=!tableRecords.length;
  }
  function status() {
    const n=filterRecords().length, shown=Math.min(n,failed?FALLBACK_LIMIT:LIMIT);
    text('three-status',(failed ? failed+' | 2D fallback and evidence records available. ' : V ? '3D ready. ' : 'Loading offline 3D. ')+
      nf(shown)+' / '+nf(n)+' records drawn'+(shown<n?' (display limit; full records in table/TSV)':'')+'.');
    $('three-retry').hidden=!failed;
    for (const id of ['three-rotate','three-pan','three-zoom-in','three-zoom-out','three-reset']) $(id).disabled=!!failed;
  }
  function fallback() {
    canvas.hidden=true; $('three-labels').hidden=true; $('three-fallback').hidden=false;
    $('three-records').open=true;
    const root=$('three-fallback'); root.replaceChildren();
    const h=Math.max(190,model.height*12+65), svg=svgNode(root,'svg',{viewBox:'0 0 1060 '+h,role:'img','aria-label':'2D native-coordinate fallback'});
    const fy=y=>35-y*12, fx=x=>25+(x+50)*10;
    for (const l of model.loci) {
      svgNode(svg,'text',{x:25,y:fy(l.top)-12,fill:'#253541'},l.label+' / '+l.chr+' '+span(l.window.start,l.window.end));
      for (const lane of l.lanes) svgNode(svg,'line',{x1:25,x2:fx(l.endX),y1:fy(lane.y),y2:fy(lane.y),stroke:'#d8e0e3','stroke-width':2});
    }
    drawable=renderRecords(FALLBACK_LIMIT);
    for (const r of drawable) {
      const attrs=r.ribbon ? {d:`M${fx(r.x0)},${fy(r.y)} L${fx(r.x1)},${fy(r.y)} L${fx(r.ribbon.x1)},${fy(r.ribbon.y)} L${fx(r.ribbon.x0)},${fy(r.ribbon.y)} Z`,opacity:.35} :
        {x:fx(r.x0),y:fy(r.y)-4,width:fx(r.x1)-fx(r.x0),height:8};
      const mark=svgNode(svg,r.ribbon?'path':'rect',{...attrs,fill:r.color,tabindex:0,role:'button','aria-label':value(r.record.kind)+' '+span(r.start,r.end),'data-evidence-id':r.id});
      svgNode(mark,'title',{},value(r.record.kind)+' '+span(r.start,r.end));
      mark.onclick=()=>selectRecord(r);
      mark.onkeydown=e=>{if(e.key==='Enter'||e.key===' '){e.preventDefault();selectRecord(r)}};
    }
    status();
  }
  function disposeScene() {
    if (!group) return;
    group.traverse(o=>{o.geometry?.dispose(); if(o.material) for(const m of Array.isArray(o.material)?o.material:[o.material])m.dispose();});
    scene.remove(group); group=null; meshes=[]; labels=[]; highlight=null; $('three-labels').replaceChildren();
  }
  function fail(reason) {
    failed=reason; renderedModel=null; cancelAnimationFrame(frame); frame=0;
    controls?.dispose(); controls=null; observer?.disconnect(); observer=null;
    disposeScene(); renderer?.dispose(); renderer=null;
    if (model) fallback();
  }
  function label3D(name,x,y,kind='three-locus') {
    const element=node('span',{class:kind},name,$('three-labels'));
    labels.push({element,point:new V.Vector3(x,y,1.2)});
  }
  function schedule() { if(active && renderer && !frame) frame=requestAnimationFrame(render); }
  function render() {
    frame=0;
    if(!active || !renderer || !model) return;
    const w=area.clientWidth,h=area.clientHeight;
    if(!w||!h)return;
    renderer.setSize(w,h,false);
    camera.left=-60*w/h; camera.right=60*w/h; camera.top=60; camera.bottom=-60;
    camera.updateProjectionMatrix();
    if(pendingFit){fit();pendingFit=false;}
    renderer.render(scene,camera); frames++; renderedModel=model;
    const boxes=[];
    for(const label of [...labels].sort((a,b)=>Number(a.element.classList.contains('three-axis'))-Number(b.element.classList.contains('three-axis')))){
      const p=label.point.clone().project(camera),el=label.element;
      el.hidden=false;el.style.transform='none';
      const ew=el.offsetWidth,eh=el.offsetHeight;
      const x=Math.max(3,Math.min(w-ew-3,(p.x+1)*w/2-(el.classList.contains('three-axis')?ew/2:0)));
      const y=(1-p.y)*h/2+(el.classList.contains('three-axis')?3:-eh);
      let placed=false;
      for(const dy of [0,eh+3,-eh-3,2*(eh+3)]){
        const top=Math.max(2,Math.min(h-eh-2,y+dy)),box={x,y:top,w:ew,h:eh};
        if(boxes.some(b=>x<b.x+b.w+3&&x+ew+3>b.x&&top<b.y+b.h+2&&top+eh+2>b.y))continue;
        el.style.left=x+'px';el.style.top=top+'px';boxes.push(box);placed=true;break;
      }
      el.hidden=!placed||Math.abs(p.z)>1;
    }
  }
  function fit() {
    if(!camera||!model)return;
    const center=-model.height/2+2, ratio=area.clientWidth/Math.max(1,area.clientHeight);
    controls.target.set(0,center,0); camera.position.set(9,center+23,90);
    camera.zoom=1;camera.lookAt(controls.target);camera.updateMatrixWorld();
    const bounds=projectedBounds();
    const offset=new V.Vector3((bounds.maxX+bounds.minX)/2,(bounds.maxY+bounds.minY)/2,0).applyQuaternion(camera.quaternion);
    camera.position.add(offset);controls.target.add(offset);
    const marginX=6,marginY=7;
    camera.zoom=Math.min(120*ratio/(bounds.maxX-bounds.minX+marginX*2),120/(bounds.maxY-bounds.minY+marginY*2));
    camera.updateProjectionMatrix();controls.update();
  }
  function projectedBounds() {
    const points=[];
    for(const l of model.loci)for(const x of [-51,l.endX+1])for(const y of [l.top+2,l.bottom-2])for(const z of [-1.2,1.5])points.push(new V.Vector3(x,y,z).applyMatrix4(camera.matrixWorldInverse));
    if(!points.length)points.push(new V.Vector3(-50,-10,0),new V.Vector3(50,10,0));
    return {minX:Math.min(...points.map(p=>p.x)),maxX:Math.max(...points.map(p=>p.x)),minY:Math.min(...points.map(p=>p.y)),maxY:Math.max(...points.map(p=>p.y))};
  }
  function markSelection(){
    if(!group)return;
    if(highlight){group.remove(highlight);highlight.geometry.dispose();highlight.material.dispose();highlight=null;}
    const r=drawable.find(r=>r.id===selection);if(!r||r.ribbon)return;
    highlight=new V.Mesh(new V.BoxGeometry(Math.max(.1,r.x1-r.x0)+.15,.78,.56),new V.MeshBasicMaterial({color:'#253541',wireframe:true}));
    highlight.position.set((r.x0+r.x1)/2,r.y,r.z);group.add(highlight);
  }
  function rebuild() {
    if(!model)return;
    renderedModel=null;
    table(); text('three-selection',selection==null?'No record selected':$('three-selection').textContent);
    if(failed){fallback();return;}
    if(!renderer)return;
    disposeScene(); group=new V.Group(); scene.add(group);
    const byCategory=new Map(); drawable=renderRecords(LIMIT);
    for(const r of drawable){if(r.ribbon)continue;const key=r.category+'|'+r.color;if(!byCategory.has(key))byCategory.set(key,[]);byCategory.get(key).push(r);}
    const matrix=new V.Matrix4();
    for(const records of byCategory.values()){
      const material=new V.MeshLambertMaterial({color:records[0].color});
      const mesh=new V.InstancedMesh(new V.BoxGeometry(1,1,1),material,records.length);
      for(const [i,r] of records.entries()){
        matrix.makeScale(r.x1-r.x0,.58,.32);
        matrix.setPosition((r.x0+r.x1)/2,r.y,r.z); mesh.setMatrixAt(i,matrix);
      }
      mesh.instanceMatrix.needsUpdate=true; mesh.userData.records=records; group.add(mesh);meshes.push(mesh);
    }
    for(const r of drawable.filter(r=>r.ribbon)){
      const b=r.ribbon,z=r.z;
      const g=new V.BufferGeometry();
      g.setAttribute('position',new V.Float32BufferAttribute([r.x0,r.y,z,r.x1,r.y,z,b.x1,b.y,z,r.x0,r.y,z,b.x1,b.y,z,b.x0,b.y,z],3));
      const m=new V.Mesh(g,new V.MeshBasicMaterial({color:r.color,transparent:true,opacity:.24,side:V.DoubleSide,depthWrite:false}));
      m.userData.record=r;group.add(m);meshes.push(m);
    }
    for(const l of model.loci){
      for(const lane of l.lanes){
        const baseline=new V.Mesh(new V.BoxGeometry(l.endX+50,.07,.06),new V.MeshBasicMaterial({color:'#ccd6db'}));
        baseline.position.set((l.endX-50)/2,lane.y,-.25);group.add(baseline);
      }
      label3D(l.label+' / '+l.chr,-50,l.top+1.4);
      for(const [x,bp] of [[-50,l.window.start],[l.endX,l.window.end]])label3D(nf(bp),x,l.bottom,'three-axis');
    }
    markSelection();status();schedule();
  }
  function pointerMode(next) {
    mode=next;
    $('three-rotate').setAttribute('aria-pressed',String(mode==='rotate'));
    $('three-pan').setAttribute('aria-pressed',String(mode==='pan'));
    if(controls){controls.mouseButtons.LEFT=mode==='pan'?V.MOUSE.PAN:V.MOUSE.ROTATE;controls.touches.ONE=mode==='pan'?V.TOUCH.PAN:V.TOUCH.ROTATE;}
  }
  async function boot() {
    if(renderer || failed)return;
    if(!loading)loading=Promise.resolve().then(()=>{
      if(!V){
        const s=document.createElement('script');
        s.textContent=atob($('three-vendor').textContent.trim());document.head.append(s);s.remove();
        V=window.AutoKyS3DVendor;
        if(!V)throw Error('Offline library unavailable');
        for(const [id,icon] of [['three-rotate',V.Rotate3d],['three-pan',V.Move],['three-zoom-in',V.ZoomIn],['three-zoom-out',V.ZoomOut],['three-reset',V.RotateCcw],['three-export',V.Download],['three-prev',V.ChevronLeft],['three-next',V.ChevronRight]])$(id).replaceChildren(V.createElement(icon,{'aria-hidden':'true',width:18,height:18}));
      }
      renderer=new V.WebGLRenderer({canvas,antialias:true,alpha:false,preserveDrawingBuffer:true});
      if(renderer.getContext().isContextLost())throw Error('WebGL context is still lost; reload this page');
      renderer.setPixelRatio(Math.min(devicePixelRatio||1,2));renderer.setClearColor('#f7f9fa');
      scene=new V.Scene();camera=new V.OrthographicCamera(-80,80,60,-60,.1,1000);
      scene.add(new V.HemisphereLight(0xffffff,0x7a8590,2.4));
      const light=new V.DirectionalLight(0xffffff,1.8);light.position.set(5,20,50);scene.add(light);
      controls=new V.OrbitControls(camera,canvas);controls.enableDamping=false;controls.autoRotate=false;
      controls.minZoom=.2;controls.maxZoom=80;controls.enablePan=true;
      controls.enabled=active;controls.addEventListener('change',schedule);pointerMode(mode);
      observer=new ResizeObserver(()=>{pendingFit=true;schedule();});observer.observe(area);
      canvas.hidden=false;$('three-labels').hidden=false;$('three-fallback').hidden=true;
      pendingFit=true;rebuild();
    }).catch(error=>fail('WebGL unavailable: '+error.message)).finally(()=>{loading=null;});
    await loading;
  }
  function update() {
    if(!active)return;
    const c=current();choices(c);
    const pair=selectedPair();
    const partner=pair?effective(byId.get(pair.upperId===c?.id?pair.lowerId:pair.upperId)):null;
    if(partner)requestShard(byId.get(partner.id));
    const loadState=[c,partner].map(l=>candidateCache.get(l?.id)?.status||'inline').join('|');
    if(!same(model,{candidate:c,partner,pair,loadState})){
      const previousHeight=model?.height;
      model=collect(c,pair,partner);model.loadState=loadState;selection=null;page=0;filters();
      if(model.height!==previousHeight)pendingFit=true;
      $('three-loci').replaceChildren();
      for(const l of model.loci)node('div',{},l.label+'  '+l.species+' / '+l.chr+' '+span(l.window.start,l.window.end),$('three-loci'));
      text('three-missing',model.missing.join(' | '));rebuild();
    }
    if(!renderer&&!failed)boot();
    else schedule();
  }
  function visible(on) {
    active=on;
    if(controls)controls.enabled=on;
    if(on)update();else {cancelAnimationFrame(frame);frame=0;}
  }
  canvas.addEventListener('webglcontextlost',event=>{event.preventDefault();fail('WebGL context lost');});
  canvas.addEventListener('pointerdown',event=>{pointer={x:event.clientX,y:event.clientY,id:event.pointerId};moved=false;});
  canvas.addEventListener('pointermove',event=>{if(pointer&&Math.hypot(event.clientX-pointer.x,event.clientY-pointer.y)>5)moved=true;});
  canvas.addEventListener('pointerup',event=>{
    if(!pointer||moved||pointer.id!==event.pointerId||!renderer){pointer=null;return;}pointer=null;
    const rect=canvas.getBoundingClientRect(),pos=new V.Vector2((event.clientX-rect.left)/rect.width*2-1,-(event.clientY-rect.top)/rect.height*2+1);
    const ray=new V.Raycaster();ray.setFromCamera(pos,camera);
    const hit=ray.intersectObjects(meshes,false)[0];
    if(hit)selectRecord(hit.object.userData.records?.[hit.instanceId] || hit.object.userData.record);
  });
  canvas.addEventListener('pointercancel',()=>{pointer=null;moved=true;});
  canvas.addEventListener('keydown',event=>{
    if(event.key==='Escape'){selection=null;clearInspector();text('three-selection','No record selected');table();markSelection();schedule();return;}
    if(['ArrowLeft','ArrowRight','Home','End','Enter',' '].includes(event.key)){
      event.preventDefault();const list=filterRecords();let i=list.findIndex(r=>r.id===selection);
      if(event.key==='ArrowRight')i=Math.min(list.length-1,i+1);
      else if(event.key==='ArrowLeft')i=Math.max(0,i-1);
      else if(event.key==='Home')i=0;else if(event.key==='End')i=list.length-1;
      selectRecord(list[Math.max(0,i)]);
    }
  });
  $('three-partner').onchange=()=>{pendingFit=true;clearInspector();update();};
  $('three-search').oninput=()=>{page=0;selection=null;clearInspector();rebuild();};
  $('three-prev').onclick=()=>{page--;table();};$('three-next').onclick=()=>{page++;table();};
  $('three-rotate').onclick=()=>pointerMode('rotate');$('three-pan').onclick=()=>pointerMode('pan');
  $('three-reset').onclick=()=>{pendingFit=true;schedule();};
  for(const [id,factor] of [['three-zoom-in',1.25],['three-zoom-out',.8]])$(id).onclick=()=>{if(camera){camera.zoom=Math.max(.2,Math.min(80,camera.zoom*factor));camera.updateProjectionMatrix();schedule();}};
  $('three-retry').onclick=()=>{failed='';pendingFit=true;status();boot();};
  $('three-tsv').onclick=()=>download(tsv(filterRecords().map(r=>r.record),['kind','candidateId','species','chr','start','end','source','source_line','comparisonId','upper','lower']),'text/tab-separated-values;charset=utf-8','coordinate_evidence.tsv');
  $('three-export').onclick=()=>{
    if(failed){const svg=$('three-fallback').querySelector('svg');if(svg)download(new XMLSerializer().serializeToString(svg),'image/svg+xml','coordinate_schematic.svg');return;}
    if(!renderer)return;render();
    const out=document.createElement('canvas'),w=canvas.width,h=canvas.height;out.width=w;
    const ctx=out.getContext('2d'),padding=8,lineHeight=16,paragraphGap=4,font='12px Arial';
    ctx.font=font;
    // Measure before resizing so no footer text is clipped or horizontally squeezed.
    const wrap=text=>{
      const lines=[];let line='';
      for(const word of text.split(/\s+/)){
        if(line&&ctx.measureText(line+' '+word).width<=w-padding*2){line+=' '+word;continue;}
        if(line){lines.push(line);line='';}
        for(const char of word){
          if(line&&ctx.measureText(line+char).width>w-padding*2){lines.push(line);line='';}
          line+=char;
        }
      }
      if(line)lines.push(line);return lines;
    };
    const footer=[
      'Coordinate schematic, not chromosome structure. Native coordinates: 0-based, half-open.',
      $('three-status').textContent,
      ...model.loci.map(l=>l.label+' '+l.chr+' '+span(l.window.start,l.window.end)),
    ].map(wrap);
    out.height=h+padding*2+footer.reduce((n,lines)=>n+lines.length*lineHeight,0)+(footer.length-1)*paragraphGap;
    ctx.fillStyle='#fff';ctx.fillRect(0,0,w,out.height);ctx.drawImage(canvas,0,0);
    ctx.fillStyle='#253541';ctx.font=font;
    // Preserve the screen's collision-aware label placement and opaque backing.
    const canvasBox=canvas.getBoundingClientRect(),sx=w/canvasBox.width,sy=h/canvasBox.height;
    ctx.save();ctx.textBaseline='top';
    for(const l of labels){
      if(l.element.hidden)continue;
      const box=l.element.getBoundingClientRect(),style=getComputedStyle(l.element);
      const x=(box.left-canvasBox.left)*sx,y=(box.top-canvasBox.top)*sy;
      ctx.fillStyle='#fff';ctx.fillRect(x,y,box.width*sx,box.height*sy);
      ctx.fillStyle=style.color;
      ctx.font=style.fontWeight+' '+(parseFloat(style.fontSize)*sy)+'px '+style.fontFamily;
      ctx.fillText(l.element.textContent,x+parseFloat(style.paddingLeft)*sx,y+parseFloat(style.paddingTop)*sy);
    }
    ctx.restore();
    let y=h+padding+12;
    for(const lines of footer){for(const line of lines){ctx.fillText(line,padding,y);y+=lineHeight;}y+=paragraphGap;}
    const a=node('a',{href:out.toDataURL('image/png'),download:'coordinate_schematic.png'},null,document.body);a.click();a.remove();
  };
  // Read-only diagnostics support reproducible QA without bypassing pointer actions.
  function snapshot() {
    const project=r=>{const p=new V.Vector3((r.x0+r.x1)/2,r.y,r.z+.2).project(camera);return {x:(p.x+1)*area.clientWidth/2,y:(1-p.y)*area.clientHeight/2};};
    return {active,ready:!!renderer && renderedModel===model,failed,frames,candidateId:model?.candidate?.id,
      total:model?.records.length||0,visible:drawable.length,filterCount:filterRecords().length,
      sceneBounds:renderer?model.loci.flatMap(l=>[-51,l.endX+1].flatMap(x=>[l.top+2,l.bottom-2].flatMap(y=>[-1.2,1.5].map(z=>{const p=new V.Vector3(x,y,z).project(camera);return {x:p.x,y:p.y,z:p.z};})))):[],
      camera:camera?{position:camera.position.toArray(),target:controls?.target.toArray(),zoom:camera.zoom}:null,
      records:drawable.slice(0,80).map(r=>({id:r.id,category:r.category,record:r.record,
        ...(renderer?{screen:project(r)}:{})}))};
  }
  return {visible,update,snapshot};
})();
