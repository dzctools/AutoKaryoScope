"""Add an exact, species-scoped chromosome picker to a standalone AutoKyS overview."""


def add_chrom_picker(html: str) -> str:
    """Return the enhanced overview; safe to call twice. Does not reserialize plot data."""
    if _MARKER in html:
        return html
    toolbar = '<div class="toolbar">'
    head = html.find("</head>")
    bar = html.find(toolbar, head)
    body = html.rfind("</body>")
    if not (0 <= head < bar < body and "function getCurrentData()" in html
            and "const deletedChrs" in html):
        raise ValueError("Expected a standalone AutoKyS overview with a toolbar and chromosome state")
    bar += len(toolbar)
    return "".join((html[:head], _STYLE, html[head:bar], _TRIGGER, html[bar:body],
                    _DIALOG, _MARKER, _SCRIPT, html[body:]))


_TRIGGER = """
  <button id="chromPickerOpen" type="button" aria-haspopup="dialog" aria-controls="chromPicker">Select chromosomes…</button>"""

_STYLE = """
<style>
#chromPicker{box-sizing:border-box;width:min(700px,96vw);max-height:85vh;max-height:85dvh;padding:0;
  border:1px solid #cbd5e1;border-radius:7px;background:white;color:#111827;font:13px Arial,Helvetica,sans-serif}
#chromPicker[open]{display:flex;flex-direction:column}#chromPicker::backdrop{background:rgba(17,24,39,.28)}
#chromPicker h2{font:600 17px Arial;margin:0}
#chromPicker header,#chromPicker footer,#chromPicker .cp-search{display:flex;align-items:center;gap:8px;flex-wrap:wrap;padding:10px 14px}
#chromPicker footer{border-top:1px solid #e5e7eb}#chromPicker footer output{margin-right:auto}
#chromPicker .cp-search{padding-top:0;border-bottom:1px solid #e5e7eb}
#chromPicker input[type=search]{min-width:100px;flex:1;border:1px solid #cbd5e1;border-radius:5px;padding:6px 8px}
#chromPicker button{font:inherit;cursor:pointer;color:inherit;border:1px solid #cbd5e1;border-radius:5px;background:#f8fafc;padding:5px 9px}
#chromPicker button:hover{background:#eef2ff}#chromPicker #chromPickerApply{color:white;background:#315987}
#chromPickerList{overflow:auto;overscroll-behavior:contain;padding:0 14px;min-height:4em}
#chromPicker section{padding:9px 0;border-bottom:1px solid #edf0f3}
#chromPicker section:last-child{border:0}#chromPicker .cp-heading{font-weight:600}
#chromPicker label{display:inline-flex;align-items:center;gap:5px;overflow-wrap:anywhere;min-width:0;cursor:pointer}
#chromPicker small{color:#596772;margin-left:8px}#chromPicker .cp-grid{display:grid;
  grid-template-columns:repeat(auto-fill,minmax(min(145px,100%),1fr));gap:5px 8px;padding:7px 0 0 14px}
#chromPicker .cp-more{margin:7px 0 0 14px}
@media print{#chromPicker{display:none!important}}
</style>
"""

_DIALOG = """
<dialog id="chromPicker" aria-labelledby="chromPickerTitle">
 <header><h2 id="chromPickerTitle">Select species and chromosomes</h2></header>
 <div class="cp-search"><input id="chromPickerSearch" type="search" placeholder="Search species or chromosome"
   aria-label="Search species or chromosome" autofocus>
  <button id="chromPickerAll" type="button">Select all</button><button id="chromPickerNone" type="button">Clear all</button>
  <button id="chromPickerMatches" type="button" hidden>Select matches</button>
  <button id="chromPickerNoMatches" type="button" hidden>Clear matches</button></div>
 <div id="chromPickerList"></div>
 <footer><output id="chromPickerCount" aria-live="polite"></output>
  <button id="chromPickerCancel" type="button">Cancel</button><button id="chromPickerApply" type="button">Apply</button></footer>
</dialog>
"""

_MARKER = '<script id="aks-chrom-picker-v1">'
_SCRIPT = r"""
(() => {
  "use strict";
  const by = id => document.getElementById("chromPicker" + id);
  const dialog = by(""), open = by("Open"), search = by("Search"), list = by("List");
  open.closest(".toolbar").prepend(open);
  const groups = GENOMES.map((g, row) => ({
    row, label: g.label, entries: g.records.map(r => ({
      name:r.seq_id, alias:window.atlasChrNames?.[g.label]?.[r.seq_id]||"", key:chrColorKey(row,r.seq_id),
      terms:(g.label+" "+r.seq_id+" "+(window.atlasChrNames?.[g.label]?.[r.seq_id]||"")).toLowerCase()
    }))
  }));
  const total = groups.reduce((n,g)=>n+g.entries.length,0), pageSize=96;
  let draft=new Set(), matchGroups=[], controls=[], limits=new Map();
  function node(tag,text){
    const e=document.createElement(tag);if(text!==undefined)e.textContent=text;return e;
  }
  function checkbox(caption){
    const label=node("label"), input=node("input");input.type="checkbox";
    label.append(input,node("span",caption));return [label,input];
  }
  function put(entries,on){for(const e of entries){if(on)draft.add(e.key);else draft.delete(e.key)}}
  function update(){
    by("Count").value=draft.size+" / "+total+" chromosomes selected";
    for(const {g,group,count,checks} of controls){
      const n=g.entries.reduce((s,e)=>s+Number(draft.has(e.key)),0);
      group.checked=n>0&&n===g.entries.length;group.indeterminate=n>0&&n<g.entries.length;
      count.textContent=n+" / "+g.entries.length;
      for(const [box,key] of checks)box.checked=draft.has(key);
    }
  }
  function render(){
    const words=search.value.toLowerCase().trim().split(/\s+/).filter(Boolean);
    matchGroups=[];controls=[];
    const fragment=document.createDocumentFragment();
    for(const g of groups){
      const matches=words.length?g.entries.filter(e=>words.every(w=>e.terms.includes(w))):g.entries;
      if(!matches.length)continue;
      matchGroups.push(matches);
      const section=node("section"), [heading,group]=checkbox(g.label),count=node("small"),grid=node("div");
      const checks=[];heading.className="cp-heading";group.dataset.species=String(g.row);
      heading.title="Select or clear every chromosome in this species";
      group.onchange=()=>{put(g.entries,group.checked);update()};
      grid.className="cp-grid";section.append(heading,count,grid);
      const limit=limits.get(g.row)||pageSize;
      for(const e of matches.slice(0,limit)){
        const [label,box]=checkbox(e.alias?e.alias+" · "+e.name:e.name);box.dataset.row=String(g.row);box.dataset.chr=e.name;
        box.onchange=()=>{put([e],box.checked);update()};grid.append(label);checks.push([box,e.key]);
      }
      if(matches.length>limit){
        const more=node("button","Show more ("+(matches.length-limit)+")");more.type="button";more.className="cp-more";
        more.onclick=()=>{limits.set(g.row,limit+pageSize);render()};section.append(more);
      }
      controls.push({g,group,count,checks});fragment.append(section);
    }
    if(!controls.length)fragment.append(node("p","No matching chromosomes."));
    list.replaceChildren(fragment);
    by("Matches").hidden=by("NoMatches").hidden=!words.length;
    by("Matches").disabled=by("NoMatches").disabled=!matchGroups.length;
    update();
  }
  open.onclick=()=>{
    draft=new Set();
    for(const g of getCurrentData().genomes){
      for(const r of g.records)draft.add(chrColorKey(g.rowIndex,r.seq_id));
    }
    search.value="";limits.clear();render();dialog.showModal();list.scrollTop=0;search.focus();
  };
  search.oninput=()=>{limits.clear();render();list.scrollTop=0};
  by("All").onclick=()=>{for(const g of groups)put(g.entries,true);update()};
  by("None").onclick=()=>{draft.clear();update()};
  for(const [id,on] of [["Matches",true],["NoMatches",false]]){
    by(id).onclick=()=>{for(const entries of matchGroups)put(entries,on);update()};
  }
  by("Cancel").onclick=()=>dialog.close();
  by("Apply").onclick=()=>{
    focus=[];
    document.getElementById("focusRow").value="auto";document.getElementById("focusChr").value="";
    updateChromDatalist("focusRow","focusChrList");
    deletedChrs.clear();
    for(const g of groups)for(const e of g.entries)if(!draft.has(e.key))deletedChrs.add(e.key);
    dialog.close();draw();
  };
})();
</script>
"""
