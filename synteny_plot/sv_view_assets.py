"""Dependency-free SV evidence overlay assets for existing native SVG plots.

The host supplies a resolved bundle and native axes, then calls ``draw`` after
each base redraw. Neither strand interpretation nor event calling happens here.
"""

SV_VIEW_CSS = r"""
.autokys-sv-view {
  box-sizing: border-box; width: 100%; max-width: 100%; min-width: 0;
  color: #292d32; background: #fff; font: 12px/1.4 Arial, Helvetica, sans-serif;
  letter-spacing: 0; text-align: left;
}
.autokys-sv-view *, .autokys-sv-view *::before, .autokys-sv-view *::after {
  box-sizing: border-box; letter-spacing: 0;
}
.autokys-sv-view [hidden] { display: none !important; }
.autokys-sv-view .sv-toolbar {
  display: flex; align-items: center; flex-wrap: wrap; gap: 6px 12px;
  padding: 7px 8px; border-block: 1px solid #dedfe2; max-width: 100%;
}
.autokys-sv-view label, .autokys-sv-view .sv-types {
  display: inline-flex; align-items: center; gap: 4px; margin: 0; min-width: 0;
}
.autokys-sv-view .sv-types { flex-wrap: wrap; border: 0; padding: 0; gap: 5px 9px; }
.autokys-sv-view .sv-types legend { float: left; margin: 0 5px 0 0; padding: 0; }
.autokys-sv-view input, .autokys-sv-view select, .autokys-sv-view button {
  font: inherit; color: inherit; max-width: 100%; margin: 0;
}
.autokys-sv-view input[type=checkbox] { width: 14px; height: 14px; accent-color: #3c695a; }
.autokys-sv-view input[type=number] {
  width: 72px; min-width: 60px; padding: 3px 4px; background: #fff;
  border: 1px solid #b9bec3; border-radius: 3px;
}
.autokys-sv-view input[type=color] {
  width: 24px; height: 21px; padding: 1px; cursor: pointer;
  border: 1px solid #b9bec3; border-radius: 3px; background: #fff;
}
.autokys-sv-view select {
  width: 155px; padding: 3px 4px; border: 1px solid #b9bec3;
  border-radius: 3px; background: #fff;
}
.autokys-sv-view button {
  cursor: pointer; border: 1px solid #b9bec3; background: #f7f8f8;
  border-radius: 3px; padding: 3px 7px; min-height: 27px;
}
.autokys-sv-view button:hover:not(:disabled) { background: #eaf1ed; }
.autokys-sv-view button:disabled { cursor: default; opacity: .5; }
.autokys-sv-view :focus-visible, .sv-evidence-layer .sv-record:focus-visible {
  outline: 2px solid #167563; outline-offset: 2px;
}
.autokys-sv-view .sv-exports { display: inline-flex; align-items: center; gap: 4px; }
.autokys-sv-view .sv-type-choice { display: inline-flex; align-items: center; gap: 4px; }
.autokys-sv-view .sv-swatch { display: inline-block; width: 9px; height: 9px; flex: 0 0 9px; }
.autokys-sv-view .sv-legend {
  display: flex; align-items: center; flex-wrap: wrap; gap: 5px 14px; padding: 3px 8px;
}
.autokys-sv-view .sv-legend,
.autokys-sv-view .sv-summary,
.autokys-sv-view .sv-bundle-summary,
.autokys-sv-view [data-role="sources"],
.autokys-sv-view [data-role="records"] { display: none !important; }
.autokys-sv-view .sv-source-key { display: inline-flex; align-items: center; gap: 4px; }
.autokys-sv-view .sv-source-line { display: inline-block; width: 20px; border-top: 2px solid #50565a; }
.autokys-sv-view .sv-source-line.syri { border-top-style: dashed; }
.autokys-sv-view .sv-source-line.svim-asm { border-top-style: dotted; }
.autokys-sv-view .sv-summary { padding: 2px 8px; overflow-wrap: anywhere; }
.autokys-sv-view .sv-bundle-summary { color: #555b60; }
.autokys-sv-view details { max-width: 100%; padding: 3px 8px; border-top: 1px solid #eceef0; }
.autokys-sv-view summary { cursor: pointer; padding: 3px 0; }
.autokys-sv-view pre { white-space: pre-wrap; overflow-wrap: anywhere; font: 11px/1.4 monospace; }
.autokys-sv-view .sv-scroll { overflow: auto; max-width: 100%; max-height: 330px; }
.autokys-sv-view .sv-pagination { display: flex; align-items: center; flex-wrap: wrap; gap: 8px; padding: 5px 0; }
.autokys-sv-view table { border-collapse: collapse; width: 100%; font: inherit; }
.autokys-sv-view th, .autokys-sv-view td {
  text-align: left; vertical-align: top; padding: 5px 7px;
  border-bottom: 1px solid #e4e6e8; overflow-wrap: anywhere; min-width: 70px;
}
.autokys-sv-view th { background: #f5f6f6; position: sticky; top: 0; }
.autokys-sv-view a { color: #176c61; text-decoration: underline; overflow-wrap: anywhere; }
.autokys-sv-view .sv-inspector {
  border-top: 1px solid #c8ceca; padding: 7px 8px; max-width: 100%;
}
.autokys-sv-view .sv-inspector-head { display: flex; align-items: center; justify-content: space-between; gap: 8px; }
.autokys-sv-view .sv-fields { display: grid; grid-template-columns: minmax(82px, 120px) minmax(0, 1fr); gap: 3px 8px; margin: 6px 0; }
.autokys-sv-view .sv-fields dt { font-weight: bold; }
.autokys-sv-view .sv-fields dd { margin: 0; overflow-wrap: anywhere; white-space: pre-wrap; }
.autokys-sv-view .sv-tooltip {
  position: fixed; z-index: 10000; pointer-events: none; width: 360px;
  max-width: calc(100vw - 16px); max-height: calc(100vh - 16px); overflow: auto;
  padding: 7px 9px; border: 1px solid #9da9a1; border-radius: 4px;
  background: #fff; color: #292d32; box-shadow: 0 2px 9px #0002;
}
.sv-evidence-layer { pointer-events: none; }
.sv-evidence-layer .sv-record { cursor: pointer; pointer-events: stroke; }
.sv-evidence-layer :is(.sv-bracket, .sv-rail) { fill: none; stroke-width: 2; pointer-events: none; }
.sv-evidence-layer .sv-hit { fill: none; stroke: transparent; stroke-width: 10; pointer-events: stroke; }
.sv-evidence-layer .sv-record:focus :is(.sv-bracket, .sv-rail) { stroke-width: 3.5; }
@media (max-width: 480px) {
  .autokys-sv-view .sv-toolbar { gap: 6px 9px; }
  .autokys-sv-view .sv-types { flex-basis: 100%; }
  .autokys-sv-view .sv-fields { grid-template-columns: 85px minmax(0, 1fr); }
}
@media print { .autokys-sv-view { display: none; } }
"""


SV_VIEW_JS = r"""
(function (global) {
  "use strict";
  const NS = "http://www.w3.org/2000/svg";
  const COLORS = {INV_LIKE: "#007c91", INV: "#7851a9", DEL: "#c43e48", INS: "#218357", DUP: "#2879b8",
    TRANS: "#93613e", BND: "#b15c23", PARTNER_SWITCH: "#7b3c70",
    RECIPROCAL_TRANSLOCATION_LIKE: "#b23578", FRAG_INV: "#f97316", INS_DEL: "#0d9488", OTHER: "#757b80"};
  // The palette and precedence used by the initial AutoKaryoScope ribbon view.
  const RIBBON_COLORS = {INV_LIKE:"#007c91", SYN:"#b0b0b0", INV:"#dc2626", FRAG_INV:"#f97316", FUSION:"#dc2626",
    TRANS:"#dc2626", INS:"#16a34a", DEL:"#f59e0b", INS_DEL:"#0d9488", OTHER:"#64748b"};
  const RIBBON_PRIORITY = {INV_LIKE:0, SYN:0, INS_DEL:1, INS:2, DEL:2, FRAG_INV:2, INV:3, TRANS:4, FUSION:4};
  const CALLERS = ["autokys", "syri", "svim-asm"];
  const NAMES = {autokys: "AutoKyS", "autokys-typed": "AutoKyS (experimental)", syri: "SyRI",
    "svim-asm": "SVIM-asm", paftools: "paftools.js", assemblytics: "Assemblytics", mumandco: "MUM&Co",
    nucdiff: "NucDiff", svanalyzer: "SVanalyzer", dipcall: "dipcall", pav: "PAV", svmu: "SVMU",
    gsalign: "GSAlign", "smartie-sv": "smartie-sv", sniffles: "Sniffles", cutesv: "cuteSV", pbsv: "pbsv",
    manta: "Manta", delly: "Delly", svim: "SVIM"};
  const LANES = {autokys: 0, "autokys-typed": 18, syri: 6, "svim-asm": 12};
  const DASHES = {autokys: "", "autokys-typed": "4 2 1 2", syri: "6 3", "svim-asm": "1 3"};
  const PALETTE_KEY = "AutoKyS.svPalette.v1";
  const validColor = value => typeof value === "string" && /^#[0-9a-f]{6}$/i.test(value);
  const SHARED = Symbol.for("AutoKySSVView.instances");
  const mounts = new WeakMap();
  let serial = 0;
  const text = value => value == null ? "not reported" : String(value);
  const finite = value => typeof value === "number" && Number.isFinite(value);
  const json = value => { try { return JSON.stringify(value, null, 2); } catch (_) { return text(value); } };
  const name = caller => NAMES[caller] || text(caller);
  const kind = event => Object.hasOwn(COLORS, event.type) ? event.type : "OTHER";
  const size = event => finite(event.sizeBp) && event.sizeBp >= 0 ? event.sizeBp : null;
  const countBy = events => events.reduce((out, event) => {
    out[event.caller] = (out[event.caller] || 0) + 1; return out;
  }, Object.create(null));

  function mount(options) {
    const {id, svg, container, getAxes, onChange, bundle} = options;
    if (!svg || svg.namespaceURI !== NS || !container || typeof getAxes !== "function") {
      throw new TypeError("AutoKySSVView.mount requires svg, container and getAxes");
    }
    if (!bundle || typeof bundle !== "object" || typeof bundle.then === "function") {
      throw new TypeError("Await the SV bundle before calling AutoKySSVView.mount");
    }
    if (mounts.has(container)) mounts.get(container).destroy();
    const doc = container.ownerDocument;
    const win = doc.defaultView;
    const owner = "sv-" + (++serial) + "-" + String(id || "view");
    const events = Array.isArray(bundle.events) ? bundle.events.filter(e => e && typeof e === "object") : [];
    const drawIntervals = options.drawIntervals === true;
    const rails = options.intervalStyle === "rail";
    const colorLinks = options.colorLinks === true;
    const defaults = colorLinks ? {...RIBBON_COLORS, ...options.ribbonColors} : COLORS;
    const eventLinks = bundle.alignmentLinks || {};
    const linkEvents = new Map();
    const availableTypes = new Set(events.map(kind));
    const TYPES = Object.keys(COLORS).filter(k => availableTypes.has(k) || ["INV","DEL","INS","DUP","TRANS","OTHER"].includes(k));
    const assessments = Array.isArray(bundle.assessments) ? bundle.assessments : [];
    const uncertain = assessments.filter(a => a && a.status === "UNCERTAIN" && a.check === "orientation").length;
    const metadata = new Map((Array.isArray(bundle.callers) ? bundle.callers : []).filter(c => c && c.id).map(c => [c.id, c]));
    const callers = Array.from(new Set((bundle.importedFiles ? [] : CALLERS).concat(Array.from(metadata.keys()),
      events.map(e => e.caller).filter(c => typeof c === "string"))));
    const totals = countBy(events);
    const byCaller = bundle.counts && bundle.counts.byCaller || {};
    function totalFor(c) {
      const meta = metadata.get(c) || {};
      const count = Object.prototype.hasOwnProperty.call(byCaller, c) ? byCaller[c] :
        Object.prototype.hasOwnProperty.call(meta, "count") ? meta.count :
        meta.status && meta.status !== "ok" ? null : (totals[c] || 0);
      return finite(count) ? String(count) : "unknown (" + text(meta.status) + "; " + (totals[c] || 0) + " available)";
    }
    const state = options.sharedState || {};
    if (!state.palette) {
      try { state.palette = JSON.parse(win.localStorage.getItem(PALETTE_KEY)) || {}; }
      catch (_) { state.palette = {}; }
    }
    if (typeof state.palette !== "object" || Array.isArray(state.palette)) state.palette = {};
    const colorFor = type => validColor(state.palette[type]) ? state.palette[type] : (defaults[type] || defaults.OTHER);
    function persistPalette() {
      try { win.localStorage.setItem(PALETTE_KEY, JSON.stringify(state.palette)); } catch (_) {}
    }
    function normalizeState() {
      if (typeof state.enabled !== "boolean") state.enabled = true;
      if (!callers.includes(state.caller) && state.caller !== "all") state.caller = "all";
      if (!finite(state.minimumMb) || state.minimumMb < 0) state.minimumMb = 0;
      if (state.types === undefined) state.types = null;
      if (state.types !== null && !Array.isArray(state.types)) {
        state.types = state.types && typeof state.types[Symbol.iterator] === "function" ? Array.from(state.types) : null;
      }
    }
    normalizeState();
    if (!state[SHARED]) Object.defineProperty(state, SHARED, {value: new Set(), configurable: true});
    const peers = state[SHARED];
    let layer = null, active = [], inAxes = [], pinned = null, revision = 0, destroyed = false;

    function el(tag, className, value, parent) {
      const node = doc.createElement(tag);
      if (className) node.className = className;
      if (value !== undefined) node.textContent = value;
      if (parent) parent.appendChild(node);
      return node;
    }
    function role(node, value) { node.dataset.role = value; return node; }
    function control(node, value) { role(node, value); node.classList.add("sv-control-" + value); return node; }
    function stop(event) { event.stopPropagation(); }
    function stopPointers(node) {
      for (const event of ["pointerdown", "pointerup", "pointermove", "pointercancel", "mousedown", "mouseup", "click", "dblclick", "touchstart", "touchend"]) {
        node.addEventListener(event, stop);
      }
    }
    const root = el("div", "autokys-sv-view", undefined, container);
    root.dataset.svView = String(id || "view");
    stopPointers(root);
    const toolbar = role(el("div", "sv-toolbar", undefined, root), "toolbar");
    toolbar.setAttribute("role", "group"); toolbar.setAttribute("aria-label", "SV evidence filters");
    function checkbox(parent, label, roleName) {
      const wrap = el("label", "", undefined, parent);
      const input = control(el("input", "", undefined, wrap), roleName); input.type = "checkbox";
      el("span", "", label, wrap); return input;
    }
    const enabled = checkbox(toolbar, colorLinks ? "SV color" : drawIntervals ? "SV calls" : "SV records", "enabled");
    const includeFiltered = bundle.importedFiles
      ? checkbox(toolbar, "Include filtered calls", "includeFiltered") : null;
    const sourceLabel = el("label", "", "SV caller", toolbar);
    const caller = control(el("select", "", undefined, sourceLabel), "caller");
    el("option", "", "All callers", caller).value = "all";
    for (const value of callers) el("option", "", name(value), caller).value = value;
    const minLabel = el("label", "", "Min Mb", toolbar);
    const minimum = control(el("input", "", undefined, minLabel), "minimum-mb");
    minimum.type = "number"; minimum.min = "0"; minimum.step = "0.1";
    minimum.setAttribute("aria-label", "Minimum SV size (Mb)");
    const typeGroup = role(el("fieldset", "sv-types", undefined, toolbar), "types");
    el("legend", "", "Type & color", typeGroup);
    const typeInputs = new Map();
    const paletteInputs = new Map();
    for (const value of TYPES) {
      const group = el("span", "sv-type-choice", undefined, typeGroup);
      const label = value === "OTHER" ? "Other" : value.replaceAll("_", " ");
      const input = checkbox(group, label, "type-" + value.toLowerCase());
      input.value = value; typeInputs.set(value, input);
      const picker = control(el("input", "", undefined, group), "color-" + value.toLowerCase());
      picker.type = "color"; picker.title = label + " color";
      picker.setAttribute("aria-label", label + " color");
      paletteInputs.set(value, picker);
      picker.addEventListener("input", () => {
        if (!validColor(picker.value) || picker.value === colorFor(value)) return;
        state.palette[value] = picker.value;
        persistPalette();
        for (const peer of peers) peer.applyPalette();
      });
      input.addEventListener("change", () => {
        const selected = state.types === null ? TYPES.slice() : state.types.slice();
        const next = new Set(selected);
        if (input.checked) next.add(value); else next.delete(value);
        state.types = next.size === TYPES.length ? null : Array.from(next);
        changed();
      });
    }
    const exports = el("span", "sv-exports", undefined, toolbar);
    function button(parent, label, roleName, title) {
      const node = control(el("button", "", label, parent), roleName);
      node.type = "button"; node.title = title; node.setAttribute("aria-label", title); return node;
    }
    const resetColors = button(exports, "Reset colors", "reset-colors", "Reset SV type colors");
    resetColors.addEventListener("click", () => {
      state.palette = {};
      persistPalette();
      for (const peer of peers) peer.applyPalette();
    });
    const csvButton = button(exports, "\u2193 CSV", "export-csv", "Export active SV calls as CSV");
    const tsvButton = button(exports, "\u2193 TSV", "export-tsv", "Export active SV calls as TSV");
    const legend = role(el("div", "sv-legend", undefined, root), "legend");
    for (const c of callers) {
      const key = el("span", "sv-source-key", undefined, legend);
      if(drawIntervals){const line = el("i", "sv-source-line " + c, undefined, key); line.setAttribute("aria-hidden", "true");}
      el("span", "", name(c) + (c === "autokys" ? "" : " (reported)"), key);
    }
    const summary = role(el("div", "sv-summary", undefined, root), "summary");
    summary.setAttribute("aria-live", "polite");
    const bundleSummary = role(el("div", "sv-summary sv-bundle-summary", undefined, root), "bundle-summary");
    bundleSummary.textContent = "Bundle total: " + events.length + " available calls; " +
      callers.map(c => name(c) + " " + totalFor(c)).join("; ") +
      "; orientation-uncertain assessments " + uncertain;
    const sources = role(el("details", "", undefined, root), "sources");
    el("summary", "", "Sources / status", sources);
    el("p", "", "External calls are reported, not validated. Orientation assessments are not SV calls.", sources);
    el("pre", "", json({callers: bundle.callers || [], counts: bundle.counts == null ? {} : bundle.counts,
      assessments, importedSources: bundle.sources || []}), sources);
    const sourceList = el("ul", "", undefined, sources);
    const files = new Map();
    for (const event of events) {
      const file = event.source && event.source.file;
      files.set(JSON.stringify([event.caller, file]), name(event.caller) + " | " + text(file));
    }
    for (const file of files.values()) el("li", "", file, sourceList);
    const records = role(el("details", "", undefined, root), "records");
    const recordSummary = el("summary", "", "Records (0)", records);
    const scroll = el("div", "sv-scroll", undefined, records);
    scroll.tabIndex = 0; scroll.setAttribute("aria-label", "SV records");
    const table = role(el("table", "", undefined, scroll), "table");
    const head = el("tr", "", undefined, el("thead", "", undefined, table));
    for (const label of ["Record", "Source", "Native class / ID", "Size (bp)", "Reference (0-based half-open)", "Query (0-based half-open)", "Display", "Regional view"]) {
      el("th", "", label, head).scope = "col";
    }
    const tbody = el("tbody", "", undefined, table);
    const pagination = el("div", "sv-pagination", undefined, records);
    const previousPage = button(pagination, "\u2190", "table-previous", "Previous 100 records");
    const pageLabel = role(el("span", "", "", pagination), "table-page");
    pageLabel.setAttribute("aria-live", "polite");
    const nextPage = button(pagination, "\u2192", "table-next", "Next 100 records");
    let tablePage = 0;
    const pageSize = 100;
    const inspector = role(el("section", "sv-inspector", undefined, root), "inspector");
    inspector.hidden = true; inspector.setAttribute("aria-label", "Pinned SV record");
    const inspectorHead = el("div", "sv-inspector-head", undefined, inspector);
    el("strong", "", "Pinned record", inspectorHead);
    const unpin = button(inspectorHead, "\u00d7", "unpin", "Unpin record");
    const inspectorBody = role(el("div", "", undefined, inspector), "inspector-body");
    const tooltip = role(el("div", "sv-tooltip", undefined, root), "tooltip");
    tooltip.id = owner + "-tooltip"; tooltip.hidden = true; tooltip.setAttribute("role", "tooltip");

    function sourceText(event) {
      const source = event.source || {};
      return name(event.caller) + " | " + text(source.file) + (source.line == null ? "" : ":" + source.line);
    }
    function location(loc) {
      if (!loc) return "not reported";
      return text(loc.species) + " " + text(loc.chr) + ":[" + text(loc.start) + ", " + text(loc.end) + ") bp" +
        (loc.geometry === "interval" ? "" : " (" + loc.geometry + ")");
    }
    // Project each reported side independently. No strand-based inference or links.
    function project(loc, axis, side) {
      if (!loc || loc.species !== axis.species || loc.chr !== axis.chr) return null;
      if (![axis.start, axis.end, axis.x0, axis.x1, axis.y, loc.start].every(finite)) return null;
      const lo = Math.min(axis.start, axis.end), hi = Math.max(axis.start, axis.end);
      if (lo === hi) return null;
      let start, end, clipped;
      const point = loc.geometry === "anchor" || loc.geometry === "breakpoint";
      if (point) {
        if (loc.start < lo || loc.start > hi || (loc.geometry === "anchor" && loc.start === hi)) return null;
        start = end = loc.start; clipped = false;
      } else {
        if (!finite(loc.end) || loc.start === loc.end) return null;
        const nativeLo = Math.min(loc.start, loc.end), nativeHi = Math.max(loc.start, loc.end);
        start = Math.max(lo, nativeLo); end = Math.min(hi, nativeHi);
        if (start >= end) return null;
        clipped = start !== nativeLo || end !== nativeHi;
      }
      const x = bp => {
        let fraction = (bp - lo) / (hi - lo);
        if (axis.reversed) fraction = 1 - fraction;
        return axis.x0 + fraction * (axis.x1 - axis.x0);
      };
      const a = x(start), b = x(end);
      return {side, axis, start, end, clipped, x0: Math.min(a, b), x1: Math.max(a, b), anchor: point};
    }
    function passes(event) {
      return state.enabled && (state.caller === "all" || state.caller === event.caller) &&
        (event.defaultVisible !== false || state.includeFiltered === true) &&
        (state.types === null || state.types.includes(kind(event))) &&
        (state.minimumMb === 0 || (size(event) !== null && size(event) >= state.minimumMb * 1000000));
    }
    function refreshLinkColors() {
      if (!colorLinks) return;
      linkEvents.clear();
      for (const event of events) {
        if (!passes(event)) continue;
        const type = kind(event);
        for (const id of eventLinks[event.id] || []) {
          const previous = linkEvents.get(id);
          if (!previous || (RIBBON_PRIORITY[type] ?? 1) >= (RIBBON_PRIORITY[kind(previous)] ?? 1)) {
            linkEvents.set(id, event);
          }
        }
      }
    }
    function linkStyle(id) {
      if (!colorLinks || !state.enabled) return null;
      const event = linkEvents.get(id);
      if (!event) return null;
      const type = kind(event);
      return {type, color: colorFor(type), caller: event.caller};
    }
    refreshLinkColors();
    function displayText(segments) {
      if (!segments.length) return "Outside active filters / axes";
      return segments.map(s => s.side + ": [" + s.start + ", " + s.end + ") bp" +
        (s.clipped ? " (clipped)" : " (not clipped)")).join("; ");
    }
    function href(value) {
      if (typeof value !== "string" || !value.trim()) return null;
      try {
        const url = new URL(value, doc.baseURI);
        return ["http:", "https:", "file:"].includes(url.protocol) ? url.href : null;
      } catch (_) { return null; }
    }
    function regional(parent, event) {
      const url = href(event.viewHref);
      if (!url) return;
      const link = role(el("a", "", "Regional view", parent), "regional-view");
      link.href = url; link.target = "_blank"; link.rel = "noopener noreferrer";
    }
    function fields(parent, event, segments) {
      const dl = el("dl", "sv-fields", undefined, parent);
      const pairs = [
        ["Source", sourceText(event)],
        ["Record", text(event.id)],
        ["Native class / ID", text(event.nativeType) + " / " + text(event.nativeId)],
        ["Type / status", text(event.type) + " / " + text(event.status)],
        ["Case / pair", text(event.case) + " / " + text(event.pair)],
        ["Reference", event.ref ? location(event.ref) : "Reference coordinates not reported"],
        ["Query", event.qry ? location(event.qry) : "Query coordinates not reported"],
        ["Coordinates", "Native bp; 0-based half-open"],
        ["Size", size(event) === null ? "not reported" : size(event) + " bp (" + (size(event) / 1000000) + " Mb)"],
        ["Display", displayText(segments)],
        // Evidence is retained in the bundle/export for auditability, but is
        // intentionally not rendered in the interactive panel.
      ];
      for (const [label, value] of pairs) { el("dt", "", label, dl); el("dd", "", value, dl); }
    }
    function showInspector() {
      inspector.hidden = !pinned;
      inspectorBody.replaceChildren();
      if (!pinned) return;
      const item = active.find(item => item.event === pinned);
      fields(inspectorBody, pinned, item ? item.segments : []);
      regional(inspectorBody, pinned);
    }
    function pin(event) {
      pinned = event; hideTooltip(); showInspector();
      if (layer) for (const target of layer.querySelectorAll(".sv-record")) {
        target.setAttribute("aria-pressed", String(events[Number(target.dataset.eventIndex)] === pinned));
      }
    }
    function hideTooltip() {
      tooltip.hidden = true;
      if (layer) for (const node of layer.querySelectorAll("[aria-describedby]")) node.removeAttribute("aria-describedby");
    }
    function moveTooltip(event, target) {
      const bounds = target.getBoundingClientRect();
      const x = finite(event.clientX) && event.type !== "focus" ? event.clientX : bounds.left;
      const y = finite(event.clientY) && event.type !== "focus" ? event.clientY : bounds.bottom;
      const w = tooltip.offsetWidth, h = tooltip.offsetHeight;
      tooltip.style.left = Math.max(8, Math.min(x + 12, win.innerWidth - w - 8)) + "px";
      tooltip.style.top = Math.max(8, Math.min(y + 12, win.innerHeight - h - 8)) + "px";
    }
    function showTooltip(event, target, item) {
      if (pinned) return;
      tooltip.replaceChildren(); fields(tooltip, item.event, item.segments);
      tooltip.hidden = false; target.setAttribute("aria-describedby", tooltip.id);
      moveTooltip(event, target);
    }
    unpin.addEventListener("click", () => { pinned = null; hideTooltip(); showInspector();
      if (layer) for (const node of layer.querySelectorAll(".sv-record")) node.setAttribute("aria-pressed", "false");
    });
    root.addEventListener("keydown", event => {
      if (event.key === "Escape") { event.stopPropagation(); unpin.click(); }
    });

    function drawMarker(parent, item, segment) {
      const event = item.event;
      const y = segment.axis.y + (LANES[event.caller] == null ? 24 : LANES[event.caller]);
      const d = segment.anchor ? "M " + segment.x0 + " " + y + " v 5" :
        rails ? "M " + segment.x0 + " " + y + " H " + Math.max(segment.x0 + 2, segment.x1) :
        "M " + segment.x0 + " " + (y + 7) + " V " + y + " H " + segment.x1 + " V " + (y + 7);
      const g = doc.createElementNS(NS, "g");
      g.setAttribute("class", "sv-record"); g.setAttribute("tabindex", "0");
      g.setAttribute("role", "button"); g.setAttribute("aria-pressed", String(pinned === event));
      g.setAttribute("aria-label", sourceText(event) + "; " + text(event.nativeType) + " " + text(event.nativeId) +
        "; " + segment.side + " " + location(event[segment.side === "ref" ? "ref" : "qry"]) +
        (segment.clipped ? "; clipped" : "; not clipped"));
      g.dataset.eventId = text(event.id); g.dataset.eventIndex = String(item.index);
      g.dataset.caller = text(event.caller); g.dataset.side = segment.side;
      g.dataset.clipped = String(segment.clipped); g.dataset.type = kind(event);
      const visibleMark = rails ? "sv-rail" : "sv-bracket";
      for (const cls of ["sv-hit", visibleMark]) {
        const path = doc.createElementNS(NS, "path");
        path.setAttribute("class", cls); path.setAttribute("d", d);
        path.setAttribute("vector-effect", "non-scaling-stroke");
        if (cls === visibleMark) {
          path.setAttribute("fill", "none"); path.setAttribute("stroke", colorFor(kind(event)));
          path.setAttribute("stroke-width", "2"); path.setAttribute("stroke-linecap", "round");
          path.setAttribute("stroke-dasharray", DASHES[event.caller] || "");
        } else {
          path.setAttribute("fill", "none"); path.setAttribute("stroke", "transparent");
          path.setAttribute("stroke-width", "10"); path.setAttribute("pointer-events", "stroke");
        }
        g.appendChild(path);
      }
      stopPointers(g);
      g.addEventListener("pointerenter", e => showTooltip(e, g, item));
      g.addEventListener("pointermove", e => { if (!tooltip.hidden) moveTooltip(e, g); });
      g.addEventListener("pointerleave", hideTooltip);
      g.addEventListener("focus", e => showTooltip(e, g, item));
      g.addEventListener("blur", hideTooltip);
      g.addEventListener("click", () => pin(event));
      g.addEventListener("keydown", e => {
        if (["Enter", " ", "Escape"].includes(e.key)) {
          e.preventDefault(); e.stopPropagation();
          if (e.key === "Escape") unpin.click(); else pin(event);
        }
      });
      parent.appendChild(g);
    }
    let tableDirty = true;
    function drawTable() {
      if (!tableDirty || !records.open) return;
      tbody.replaceChildren();
      const first = tablePage * pageSize;
      previousPage.disabled = tablePage === 0;
      nextPage.disabled = first + pageSize >= active.length;
      pageLabel.textContent = (active.length ? first + 1 : 0) + "-" + Math.min(first + pageSize, active.length) + " of " + active.length;
      for (const item of active.slice(first, first + pageSize)) {
        const event = item.event, tr = el("tr", "", undefined, tbody);
        tr.dataset.eventId = text(event.id);
        const record = el("td", "", undefined, tr);
        const inspect = button(record, text(event.id), "inspect-record", "Inspect " + text(event.id));
        inspect.addEventListener("click", () => pin(event));
        el("td", "", sourceText(event), tr);
        const typeCell = el("td", "", undefined, tr);
        const chip = el("i", "sv-swatch", undefined, typeCell);
        chip.dataset.svColor = kind(event);
        chip.style.backgroundColor = colorFor(kind(event));
        chip.setAttribute("aria-hidden", "true");
        el("span", "", " " + text(event.nativeType) + " / " + text(event.nativeId), typeCell);
        for (const value of [size(event) === null ? "not reported" : String(size(event)),
          event.ref ? location(event.ref) : "Reference coordinates not reported",
          event.qry ? location(event.qry) : "Query coordinates not reported", displayText(item.segments)]) el("td", "", value, tr);
        regional(el("td", "", undefined, tr), event);
      }
      tableDirty = false;
    }
    records.addEventListener("toggle", drawTable);
    previousPage.addEventListener("click", () => {
      if (tablePage > 0) { tablePage--; tableDirty = true; drawTable(); scroll.scrollTop = 0; }
    });
    nextPage.addEventListener("click", () => {
      if ((tablePage + 1) * pageSize < active.length) { tablePage++; tableDirty = true; drawTable(); scroll.scrollTop = 0; }
    });

    function applyPalette() {
      for (const [type, picker] of paletteInputs) picker.value = colorFor(type);
      if (layer) for (const marker of layer.querySelectorAll(".sv-record")) {
        marker.querySelector(".sv-bracket, .sv-rail").setAttribute("stroke", colorFor(marker.dataset.type));
      }
      if (colorLinks) for (const path of svg.querySelectorAll(".link[data-ribbon-sv]")) {
        path.style.setProperty("--sv-color", colorFor(path.dataset.ribbonSv));
      }
      for (const row of table.querySelectorAll("[data-sv-color]")) {
        row.style.backgroundColor = colorFor(row.dataset.svColor);
      }
    }
    function syncControls() {
      enabled.checked = state.enabled; caller.value = state.caller; minimum.value = String(state.minimumMb);
      if (includeFiltered) includeFiltered.checked = state.includeFiltered === true;
      for (const [value, input] of typeInputs) input.checked = state.types === null || state.types.includes(value);
    }
    function collect() {
      const axes = getAxes() || [];
      const scoped = [];
      events.forEach((event, index) => {
        const segments = [];
        for (const axis of axes) {
          if (!axis) continue;
          for (const side of ["ref", "qry"]) {
            const segment = project(event[side], axis, side);
            if (segment) segments.push(segment);
          }
        }
        if (segments.length) scoped.push({event, index, segments});
      });
      return scoped;
    }
    function draw() {
      if (destroyed) return;
      revision++; normalizeState(); syncControls(); hideTooltip();
      if (layer) layer.remove();
      layer = null;
      inAxes = collect();
      active = inAxes.filter(item => passes(item.event));
      if (state.enabled && drawIntervals) {
        layer = doc.createElementNS(NS, "g"); layer.setAttribute("class", "sv-evidence-layer");
        layer.dataset.svOwner = owner; layer.setAttribute("aria-label", "Reported SV evidence");
        for (const item of active) for (const segment of item.segments) drawMarker(layer, item, segment);
        svg.appendChild(layer);
      }
      const counts = countBy(active.map(item => item.event));
      summary.textContent = (drawIntervals ? "Shown " : "Selected ") + active.length + " / " + inAxes.length + " axis calls | " +
        callers.map(c => name(c) + " " + (counts[c] || 0)).join("; ");
      recordSummary.textContent = "Records (" + active.length + ")";
      csvButton.disabled = tsvButton.disabled = !active.length;
      tablePage = 0; tableDirty = true; drawTable(); showInspector(); applyPalette();
    }
    const instance = {draw, state, applyPalette, linkStyle, destroy() {
      destroyed = true; peers.delete(instance); if (layer) layer.remove(); root.remove();
      if (mounts.get(container) === instance) mounts.delete(container);
    }};
    Object.defineProperty(instance, "revision", {get: () => revision});
    function changed() {
      refreshLinkColors();
      const previous = new Map(Array.from(peers, peer => [peer, peer.revision]));
      function finish() {
        for (const [peer, version] of previous) if (peer.revision === version) peer.draw();
      }
      let result;
      try { result = typeof onChange === "function" ? onChange(state) : undefined; }
      catch (error) { finish(); throw error; }
      if (result && typeof result.then === "function") {
        Promise.resolve(result).then(finish, error => { finish(); win.console.error(error); });
      } else finish();
    }
    enabled.addEventListener("change", () => {
      if (state.enabled === enabled.checked) return;
      state.enabled = enabled.checked; changed();
    });
    if (includeFiltered) includeFiltered.addEventListener("change", () => {
      state.includeFiltered = includeFiltered.checked; changed();
    });
    caller.addEventListener("change", () => {
      if (state.caller === caller.value) return;
      state.caller = caller.value; changed();
    });
    minimum.addEventListener("change", () => {
      const value = minimum.value.trim() === "" ? NaN : Number(minimum.value);
      if (!Number.isFinite(value) || value < 0) { syncControls(); return; }
      if (state.minimumMb === value) return;
      state.minimumMb = value; changed();
    });

    const coordinateHeaders = ["species", "chr", "start_bp", "end_bp", "geometry"];
    const headers = ["id", "case", "pair", "reference", "query", "caller", "native_id", "native_class", "type", "status", "size_bp",
      "source_file", "source_line", "coordinate_system", ...coordinateHeaders.map(k => "ref_" + k),
      ...coordinateHeaders.map(k => "qry_" + k), "query_coordinates_reported", "clipped", "displayed_intervals", "view_href", "evidence"];
    function values(item) {
      const e = item.event, s = e.source || {};
      const coords = loc => loc ? [loc.species, loc.chr, loc.start, loc.end, loc.geometry] : ["", "", "", "", ""];
      return [e.id, e.case, e.pair, e.reference, e.query, e.caller, e.nativeId, e.nativeType, e.type, e.status, size(e),
        s.file, s.line, "0-based half-open", ...coords(e.ref), ...coords(e.qry), Boolean(e.qry),
        item.segments.some(segment => segment.clipped), displayText(item.segments), href(e.viewHref) || "",
        typeof e.evidence === "string" ? e.evidence : e.evidence == null ? "" : json(e.evidence)];
    }
    function exportRecords(delimiter) {
      // Exports include every active record, not only the current table page.
      const exported = collect().filter(item => passes(item.event));
      const cell = value => {
        let result = value == null ? "" : String(value);
        if (/^[\t\r\n ]*[=+@-]/.test(result)) result = "'" + result;
        return '"' + result.replace(/"/g, '""') + '"';
      };
      const rows = [headers].concat(exported.map(values));
      const data = rows.map(row => row.map(cell).join(delimiter)).join("\r\n") + "\r\n";
      const blob = new win.Blob([data], {type: (delimiter === "," ? "text/csv" : "text/tab-separated-values") + ";charset=utf-8"});
      const url = win.URL.createObjectURL(blob), link = el("a", "", undefined, root);
      link.href = url; link.download = String(id || "sv-calls").replace(/[^a-z0-9_-]+/gi, "_") + (delimiter === "," ? ".csv" : ".tsv");
      link.click(); link.remove(); win.setTimeout(() => win.URL.revokeObjectURL(url), 1000);
    }
    csvButton.addEventListener("click", () => exportRecords(","));
    tsvButton.addEventListener("click", () => exportRecords("\t"));
    mounts.set(container, instance); peers.add(instance); draw(); return instance;
  }
  global.AutoKySSVView = {mount};
})(window);
"""
