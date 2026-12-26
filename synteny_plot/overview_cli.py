"""Build an overview-first offline bundle from an existing genome map."""
import argparse
import csv
import html
import json
import tempfile
from pathlib import Path

from .chrom_picker import add_chrom_picker
from .region_cli import export_region


def build(source, manifests, out, fai_paths=None, chromosome_table=None):
    if out.exists():
        raise ValueError(f"Choose a new output directory: {out}")
    page = source.read_text(encoding="utf-8")
    if page.count('<div class="toolbar">') != 1 or "const GENOMES = " not in page or "const BLOCKS = " not in page:
        raise ValueError("Input is not an AutoKyS genome overview; a regional figure has no other chromosomes")
    if 'class="region-switch"' in page or 'id="atlasLoci"' in page:
        raise ValueError("Use the original whole-genome HTML, without pre-existing links to sibling pages")
    if fai_paths:
        from .overview_inventory import extend_inventory
        page=extend_inventory(page,fai_paths)
        # A fixed visible gap per sequence would push hundreds of scaffolds off canvas.
        page=page.replace("const gap = totalLen * CONFIG.gapRatio;",
                          "const gap = totalLen * (records.length > 64 ? Math.min(CONFIG.gapRatio, .12/(records.length-1)) : CONFIG.gapRatio);")
        page=page.replace("if (!records || records.length === 0 || !prevLayout",
                          "if (!records || records.length === 0 || records.length > 64 || !prevLayout")
    out.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=out.parent) as tmp:
        stage=Path(tmp)/"bundle"
        stage.mkdir()
        options=[]
        from .sv_visualization import embedded_bundle, attach_region
        from .sv_import import embed_pages
        evidence = embedded_bundle(page) if manifests else None
        for i,manifest in enumerate(manifests,1):
            doc=json.loads(manifest.read_text(encoding="utf-8"))
            filename=f"region_{i}.html"
            export_region(manifest,stage/filename,"index.html",mark=True)
            if evidence is not None:
                path = stage / filename
                embed_pages({path: attach_region(path.read_text(encoding="utf-8"))}, evidence)
            region=" / ".join(r["chrom"] for r in doc["rows"])
            options.append(f'<option value="{filename}">{html.escape(region)}</option>')
        controls='<label title="Fit the entire genome map into the visible canvas"><input type="checkbox" id="atlasFit" checked> Fit map</label>'
        names={}
        if chromosome_table:
            with chromosome_table.open(encoding="utf-8") as fh:
                for r in csv.DictReader(fh,delimiter="\t"):
                    if r["role"]=="assembled-molecule" and r["molecule"]=="Chromosome":
                        names.setdefault(r["species"],{})[r["accession"]]="chr"+r["chromosome"]
            if not names:
                raise ValueError("No named chromosomes in the classification table")
            controls+='<button type="button" id="atlasNuclear">Chromosomes only</button>'
        if fai_paths:
            controls+='<button type="button" id="atlasLarge" title="Only assembly records at least 3 Mb long">≥ 3 Mb</button>'
        if options:
            controls+='<select id="atlasLoci" aria-label="Available local alignments"><option value="">Local alignments ('+str(len(options))+')</option>'+''.join(options)+'</select>'
        controls+='<button type="button" id="atlasMore" aria-expanded="false">More controls</button>'
        page=page.replace('<div class="toolbar">','<div class="toolbar">'+controls,1)
        # Older gene-layer examples opened in gene-only mode. Keep that layer available.
        page=page.replace('<option value="genes" selected>Gene synteny</option>', '<option value="genes">Gene synteny</option>',1)
        script="""<style>#atlasMore{display:none}@media screen {body.atlas-fit #plotSvg{width:100%;height:100%}
body.atlas-fit #resizeHandle{display:none}body.atlas-fit #canvasWrap{width:100%;height:var(--atlas-height);overflow:auto}}
@media screen and (max-width:700px){#atlasMore{display:inline-block}.toolbar{max-height:45vh;overflow:auto}
.toolbar:not(.atlas-expanded)>:not(#chromPickerOpen):not(#atlasLarge):not(#atlasNuclear):not(#atlasLoci):not(#atlasMore):not(:has(#atlasFit)){display:none}
#atlasLoci{max-width:48vw}.toolbar input,.toolbar select{max-width:90vw}}</style>
<script>(()=>{const fit=document.getElementById('atlasFit'), toolbar=document.querySelector('.toolbar');
const size=()=>document.body.style.setProperty('--atlas-height',Math.max(180,innerHeight-toolbar.getBoundingClientRect().height-(document.getElementById('sv-panel')?.offsetHeight||0))+'px');
function update(){size();document.body.classList.toggle('atlas-fit',fit.checked)}
fit.onchange=update;window.addEventListener('resize',size);new ResizeObserver(size).observe(toolbar);update();
const more=document.getElementById('atlasMore');more.onclick=()=>more.setAttribute('aria-expanded',String(toolbar.classList.toggle('atlas-expanded')));
const large=document.getElementById('atlasLarge');if(large)large.onclick=()=>{focus=[];deletedChrs.clear();
document.getElementById('focusRow').value='auto';document.getElementById('focusChr').value='';updateChromDatalist('focusRow','focusChrList');
GENOMES.forEach((g,i)=>g.records.forEach(r=>{if(r.length<3000000)deletedChrs.add(chrColorKey(i,r.seq_id))}));draw()};
const nuclear=document.getElementById('atlasNuclear');if(nuclear)nuclear.onclick=()=>{focus=[];deletedChrs.clear();
document.getElementById('focusRow').value='auto';document.getElementById('focusChr').value='';updateChromDatalist('focusRow','focusChrList');
GENOMES.forEach((g,i)=>g.records.forEach(r=>{if(!window.atlasChrNames?.[g.label]?.[r.seq_id])deletedChrs.add(chrColorKey(i,r.seq_id))}));draw()};
const jump=document.getElementById('atlasLoci');if(jump)jump.onchange=()=>{if(jump.value){const url=jump.value;jump.value='';location.assign(url)}};})();</script>"""
        aliases=json.dumps(names,ensure_ascii=True,separators=(",",":")).replace("<","\\u003c")
        page=page.replace('</head>','<script>window.atlasChrNames='+aliases+';</script></head>',1)
        page=page.replace('</body>',script+'</body>',1)
        page=page.replace("const dy = ev.clientY - startY;", "const dy = (ev.clientY - startY) / svg.getScreenCTM().d;",1)
        (stage/"index.html").write_text(add_chrom_picker(page),encoding="utf-8")
        stage.rename(out)


def main(argv=None):
    p=argparse.ArgumentParser(prog="AutoKaryoScope overview")
    p.add_argument("--html",type=Path,required=True,help="Existing standalone whole-genome HTML")
    p.add_argument("--regions",type=Path,nargs="+",default=[],help="Optional aligned local manifests")
    p.add_argument("--fai",type=Path,nargs="+",help="Complete <species_label>.fa.fai indices, in overview species order")
    p.add_argument("--chromosome-table",type=Path,help="Verified TSV: species, accession, role, molecule, chromosome")
    p.add_argument("-o","--output",type=Path,required=True,help="New bundle directory")
    args=p.parse_args(argv)
    try:
        build(args.html,args.regions,args.output,args.fai,args.chromosome_table)
    except (OSError,ValueError,KeyError) as e:
        p.exit(2,f"AutoKaryoScope overview: {e}\n")
    print(args.output/"index.html")
