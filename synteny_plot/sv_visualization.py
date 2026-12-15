"""Attach caller-separated SV evidence to existing native-coordinate viewers.

This is a presentation adapter, not an SV caller. It never assigns events from
PAF strand, projects missing query intervals, or modifies chromosome layouts.
"""

import argparse
import base64
import gzip
import json
from pathlib import Path
import re
import shutil


def _replace(page, old, new):
    if page.count(old) != 1:
        raise ValueError("Unsupported viewer template: expected one hook " + old[:70])
    return page.replace(old, new, 1)


def _dump(value):
    return json.dumps(value, ensure_ascii=True, allow_nan=False, separators=(",", ":")).replace("<", "\\u003c")


def validate_bundle(bundle):
    if bundle.get('schemaVersion') != 1 or not isinstance(bundle.get('events'), list):
        raise ValueError('Expected schemaVersion=1 SV evidence with events array')
    seen=set()
    for event in bundle['events']:
        if not isinstance(event.get('id'),str) or not event['id'] or event['id'] in seen:
            raise ValueError('Event IDs must be nonempty and unique')
        seen.add(event['id'])
        if (event.get('caller') not in ('autokys','autokys-typed','syri','svim-asm')
                and not (event.get('imported') and isinstance(event.get('caller'), str)
                         and event['caller'].strip())):
            raise ValueError('Unrecognized SV caller')
        if not event.get('imported') and (event.get('type')=='FUSION' or str(event.get('status','')).upper() in ('UNCERTAIN','NOT_ASSESSED','LEGACY-UNVALIDATED','UNKNOWN','NOT_CALLED','NOT_EVALUATED','AMBIGUOUS','BOUNDARY_UNRESOLVED')):
            raise ValueError('Legacy fusion labels and uncertain assessments cannot become SV glyphs')
        if not event.get('imported') and event.get('caller') in ('autokys','autokys-typed') and str(event.get('status','')).upper() not in ('CANDIDATE','TYPE_SUPPORTED'):
            raise ValueError('Unknown AutoKyS assessment cannot become an SV glyph')
        if not event.get('ref') and not event.get('qry'):
            raise ValueError('An event needs at least one native interval')
        for side in (event.get('ref'),event.get('qry')):
            if side is None:continue
            if not all(isinstance(side.get(k),str) and side[k] for k in ('species','chr')):
                raise ValueError('Native intervals need exact assembly and chromosome IDs')
            a,b=side.get('start'),side.get('end')
            if not (type(a) is int and type(b) is int and 0<=a<=b<=2**53-1):
                raise ValueError('Expected safe integer 0-based half-open SV coordinates')
            if side.get('geometry') not in ('interval','anchor','breakpoint'):
                raise ValueError('Declare interval or anchor geometry')
            if (b == a) != (side['geometry'] == 'breakpoint'):
                raise ValueError('Only breakpoint coordinates are zero-width')
            if side['geometry']=='anchor' and b-a!=1:
                raise ValueError('A point anchor must be represented by one native base')
        size=event.get('sizeBp')
        if size is not None and not (type(size) is int and 0<=size<=2**53-1):
            raise ValueError('Expected a nonnegative integer SV size or null')
        href=event.get('viewHref')
        if href is not None and not re.fullmatch(r'[A-Za-z0-9_-]+\.html',href):
            raise ValueError('Unsafe regional view link')
    return bundle


def _load_assets(page, adapter, *, embedded=False):
    page = _replace(page, "</head>", '<link rel="stylesheet" href="sv_view.css"></head>')
    loader = """<script>
window.AutoKySSVReady = window.parent !== window && window.parent.AutoKySSVReady
  ? window.parent.AutoKySSVReady : null;
</script>""" if embedded else ""
    return _replace(page, "</body>", loader + '<script src="sv_evidence_data.js"></script>'
                    '<script src="sv_view.js"></script><script>' + adapter + '</script></body>')


_START = """
window.AutoKySSVReady.then(bundle => {
  window.AutoKySSVBundle = bundle;
  const host = document.getElementById("sv-panel");
"""
_END = """
  window.__svInstance.draw();
  window.addEventListener("pagehide",()=>window.__svInstance?.destroy(),{once:true});
  window.addEventListener("unload",()=>window.__svInstance?.destroy(),{once:true});
}).catch(error => {
  const host = document.getElementById("sv-panel");
  if(host) { host.textContent = "SV evidence unavailable: " + error.message; host.setAttribute("role","alert"); }
});
"""


def attach_overview(page, *, draw_intervals=False, color_links=False):
    page = _replace(page, '<div id="canvasWrap">',
                    '<section id="sv-panel" aria-label="Structural variant evidence"></section>\n<div id="canvasWrap">')
    if color_links:
        # Reuse the existing ribbon renderer, including wide fill and thin stroke.
        page = _replace(page, '''    const rawSvType = svTypeOfBlock(b);
    const svType = svDisplayFamily(rawSvType);
    const autoLinkColor = linkColorForBlock(b, visual, useWideRibbon);
    const useSVColor = svColorMode && svType !== "UNCLASSIFIED";
    const ribbonStyle = useSVColor
      ? {"style": `--sv-color: ${svColor(svType)}`}
      : {"style": `fill:${autoLinkColor};stroke:${autoLinkColor}`};
    const thinStyle = useSVColor
      ? {"style": `--sv-color: ${svColor(svType)};fill:none`}
      : {"style": `fill:none;stroke:${autoLinkColor}`};''', '''    const rawSvType = svTypeOfBlock(b);
    const svType = svDisplayFamily(rawSvType);
    const autoLinkColor = linkColorForBlock(b, visual, useWideRibbon);
    const callerRibbon = window.__svInstance?.linkStyle(b.alignmentId);
    const useSVColor = !!callerRibbon || (!window.__svInstance && svColorMode && svType !== "UNCLASSIFIED");
    const color = callerRibbon?.color || svColor(svType);
    const ribbonStyle = useSVColor
      ? {"style": `--sv-color: ${color}`}
      : {"style": `fill:${autoLinkColor};stroke:${autoLinkColor}`};
    const thinStyle = useSVColor
      ? {"style": `--sv-color: ${color};fill:none`}
      : {"style": `fill:none;stroke:${autoLinkColor}`};''')
        page = _replace(page, '''    const path = makeSvgEl("path", pathAttrs);
    const marked = highlightedAlignments.has(b);''', '''    const path = makeSvgEl("path", pathAttrs);
    if (callerRibbon) {
      path.dataset.ribbonSv = callerRibbon.type;
      if (callerRibbon.caller) path.dataset.ribbonCaller = callerRibbon.caller;
    }
    const marked = highlightedAlignments.has(b);''')
    old_height = "innerHeight-toolbar.getBoundingClientRect().height"
    if old_height in page:
        page = _replace(page, old_height, old_height +
                        "-(document.getElementById('sv-panel')?.getBoundingClientRect().height||0)")
    page = _replace(page, "  // Draw draggable green lines between rows", """
  window.__svAxes = current.genomes.flatMap((genome, i) => {
    const row = genome.rowIndex !== undefined ? genome.rowIndex : i;
    return Object.entries(layouts[row] || {}).map(([chr, item]) => ({
      species:genome.label, chr, start:0, end:item.len, x0:item.x0, x1:item.x1,
      reversed:item.reversed, y:rowYByOriginal[row]+CONFIG.barHeight/2+13+laneHeights[i]
    }));
  });
  window.__svInstance?.draw();
  // Draw draggable green lines between rows""")
    adapter = _START + """
  window.__svInstance = AutoKySSVView.mount({id:"overview", svg, container:host, bundle,
    ribbonColors: SV_COLORS, drawIntervals: """ + _dump(draw_intervals) + """, colorLinks: """ + _dump(color_links) + """, intervalStyle:"rail",
    getAxes:()=>window.__svAxes || [], onChange:()=>draw()});
  const canvas=document.getElementById("canvasWrap");
  const toolbar=document.querySelector(".toolbar");
  const fitSize=()=>{
    const height=Math.max(180,innerHeight-toolbar.getBoundingClientRect().height-host.getBoundingClientRect().height);
    document.body.style.setProperty("--atlas-height",height+"px");
    canvas.style.height="var(--atlas-height)";
  };
  const resize=new ResizeObserver(fitSize);
  resize.observe(host);resize.observe(toolbar);
  window.addEventListener("resize",fitSize);fitSize();
""" + ("draw();" if color_links else "") + _END
    return _load_assets(page, adapter)


def attach_region(page, *, embedded=False, selected_event=None):
    page = _replace(page, '<div id="viewport"',
                    '<section id="sv-panel" aria-label="Structural variant evidence"></section><div id="viewport"')
    page = _replace(page, "const keyEnd=drawKey(keyX,links,bedKeys),height=Math.max(cursor-gap+18,keyEnd+8);",
                    "const keyEnd=drawKey(keyX,links,bedKeys),height=Math.max(cursor-gap+42,keyEnd+8);")
    page = _replace(page, "  inspect();\n}\n\nfunction describe", """
  inspect();
  window.__svInstance?.draw();
}

function describe""")
    selected = _dump(selected_event)
    adapter = _START + """
  const getAxes = () => D.rows.filter(r=>!r.missing && r.species).map(r => ({
    species:r.species, chr:r.chrom, start:r.start, end:r.end, x0:gutter,
    x1:gutter+(r.end-r.start)*px, reversed:flipped.has(r.id), y:ges.get(r.id).bottom+5
  }));
  const shared = window.parent !== window
    ? (window.parent.__svSharedState ||= {enabled:true,caller:"autokys",minimumMb:0,types:null}) : undefined;
  window.__svInstance = AutoKySSVView.mount({id:"region",svg,container:host,bundle,
    getAxes,sharedState:shared,onChange:()=>draw()});
  const selectedEvent = """ + selected + """;
  if(selectedEvent)host.dataset.selectedEvent=selectedEvent;
""" + _END
    return _load_assets(page, adapter, embedded=embedded)


def attach_complex(page):
    marker = '<script type="application/json" id="catalog">'
    before, rest = page.split(marker, 1)
    raw, after = rest.split('</script>', 1)
    catalog = json.loads(raw)
    frame_marker = '<script type="application/json" id="payload">'
    frame = catalog['frame'][0] + '{"rows":[],"links":[]}' + catalog['frame'][1]
    frame = attach_region(frame, embedded=True)
    first, tail = frame.split(frame_marker, 1)
    _, last = tail.split('</script>', 1)
    catalog['frame'] = [first+frame_marker, '</script>'+last]
    page = before + marker + _dump(catalog) + '</script>' + after
    page = _replace(page, '{id:indexes.get(r.s.name),label:name(r.s.name)+" · "+r.c.label,chrom:r.c.id,',
                    '{id:indexes.get(r.s.name),species:r.s.name,label:name(r.s.name)+" · "+r.c.label,chrom:r.c.id,')
    # The parent supplies one shared bundle; child frames do not duplicate it.
    return _replace(page, '</head>', '<script src="sv_evidence_data.js"></script></head>')


def attach_centromere(page):
    page = _replace(page, '<section id="alignments-panel" role="tabpanel" aria-labelledby="tab-alignments" hidden>',
                    '<section id="alignments-panel" role="tabpanel" aria-labelledby="tab-alignments" hidden>'
                    '<section id="sv-panel" aria-label="Structural variant evidence"></section>')
    page = _replace(page, 'function drawAlignment(){', 'function baseDrawAlignment(){')
    # The wrapper is defined before asynchronous shard updates can call it.
    page = _replace(page, 'function coverageLabel(metrics,kind){', """
function drawAlignment(){baseDrawAlignment();window.__svInstance?.draw()}
function coverageLabel(metrics,kind){""")
    adapter = _START + """
  const getAxes = () => {
    const cmp=comparison();if(!cmp)return [];
    const scaleBp=Math.max(cmp.upper.end-cmp.upper.start,cmp.lower.end-cmp.lower.start);
    return [[cmp.upper,98],[cmp.lower,279]].map(([w,y])=>({
      species:w.species,chr:w.chr,start:w.start,end:w.end,x0:LEFT,
      x1:LEFT+(w.end-w.start)/scaleBp*(RIGHT-LEFT),reversed:false,y
    }));
  };
  window.__svInstance=AutoKySSVView.mount({id:"centromere",svg:$("alignment"),container:host,
    bundle,getAxes,onChange:()=>drawAlignment()});
""" + _END
    return _load_assets(page, adapter)


def bundled_loader(bundle):
    packed = base64.b64encode(gzip.compress(_dump(bundle).encode('utf-8'), mtime=0)).decode('ascii')
    # Reuse the parent's promise for srcdoc frames, including local file access.
    return """if(!window.AutoKySSVReady)window.AutoKySSVReady=(async()=>{
 const bytes=Uint8Array.from(atob(""" + json.dumps(packed) + """),c=>c.charCodeAt(0));
 const stream=new Blob([bytes]).stream().pipeThrough(new DecompressionStream("gzip"));
 return JSON.parse(await new Response(stream).text());
})();
"""


def write_assets(destination, bundle):
    from .sv_view_assets import SV_VIEW_JS, SV_VIEW_CSS
    destination = Path(destination)
    validate_bundle(bundle)
    destination.mkdir(parents=True, exist_ok=True)
    (destination/'sv_evidence.json').write_text(json.dumps(bundle, indent=2, allow_nan=False))
    (destination/'sv_evidence_data.js').write_text(bundled_loader(bundle))
    (destination/'sv_view.js').write_text(SV_VIEW_JS)
    (destination/'sv_view.css').write_text(SV_VIEW_CSS)


def attach_bundle(directory, bundle):
    """Add evidence to one complete bundle; fail closed on template drift."""
    directory = Path(directory)
    validate_bundle(bundle)
    transforms = {'index.html':attach_overview, 'complex.html':attach_complex,
                  'centromere.html':attach_centromere}
    updated = {}
    for name, transform in transforms.items():
        path = directory/name
        if path.is_file():
            text = path.read_text()
            if 'id="sv-panel"' in text:
                raise ValueError('SV evidence already attached to '+str(path))
            if name == "index.html" and bundle.get("alignmentLinks"):
                updated[name] = attach_overview(text, color_links=True)
            else:
                updated[name] = transform(text)
    if not updated:
        raise ValueError('No supported Overview, Complex or centromere page found')
    write_assets(directory, bundle)
    for name, page in updated.items():
        (directory/name).write_text(page)
    return list(updated)


def main(argv=None):
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True, help='Existing complete HTML bundle')
    parser.add_argument('--events', type=Path, required=True, help='Native-coordinate caller evidence JSON')
    parser.add_argument('--output', type=Path, required=True, help='New output directory; never overwrite the input')
    args=parser.parse_args(argv)
    if args.output.exists():
        parser.error('Choose a new output directory')
    bundle=json.loads(args.events.read_text())
    if bundle.get('schemaVersion')!=1 or not isinstance(bundle.get('events'),list):
        parser.error('Expected schemaVersion=1 SV evidence with events array')
    shutil.copytree(args.input,args.output)
    print(json.dumps({'pages':attach_bundle(args.output,bundle),'output':str(args.output)}))


if __name__=='__main__':
    main()
