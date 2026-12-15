# -*- coding: utf-8 -*-
"""HTML/CSS/JavaScript template for the interactive SVG plot."""

from . import centromere_popup

HTML_TEMPLATE = r"""<!DOCTYPE html>
<html>
<head>
<meta charset="utf-8"/>
<title>__TITLE__</title>
<style>
  body {
    margin: 0;
    font-family: Arial, Helvetica, sans-serif;
    background: var(--page-background, #ffffff);
    color: var(--text-color, #111827);
  }
  .toolbar {
    position: sticky;
    top: 0;
    z-index: 10;
    display: flex;
    align-items: center;
    gap: 8px;
    flex-wrap: wrap;
    padding: 10px 14px;
    background: var(--toolbar-background, rgba(255,255,255,0.96));
    border-bottom: 1px solid var(--toolbar-border, #e5e7eb);
    box-shadow: 0 2px 8px rgba(0,0,0,0.035);
  }
  .toolbar label {
    font-size: 13px;
    color: var(--toolbar-label, #374151);
  }
  .toolbar input, .toolbar select {
    border: 1px solid #d1d5db;
    border-radius: 8px;
    padding: 6px 8px;
    font-size: 13px;
    background: white;
  }
  .toolbar button {
    border: 1px solid #cbd5e1;
    border-radius: 8px;
    padding: 6px 12px;
    background: var(--toolbar-button-background, #f8fafc);
    cursor: pointer;
    font-size: 13px;
  }
  .toolbar button:hover {
    background: var(--toolbar-button-hover, #eef2ff);
  }
  .toolbar .check {
    display: inline-flex;
    align-items: center;
    gap: 4px;
  }
  .toolbar .check input {
    padding: 0;
  }
  .svControls {
    display: inline-flex;
    align-items: center;
    gap: 7px;
    flex-wrap: wrap;
  }
  .svSwatch {
    width: 10px;
    height: 10px;
    border-radius: 50%;
    display: inline-block;
    border: 1px solid rgba(17, 24, 39, 0.24);
  }
  .svSwatch[hidden] {
    display: none;
  }
  .toolbar .sep {
    width: 1px;
    height: 40px;
    background: var(--toolbar-border, #e5e7eb);
    margin: 0 4px;
  }
  #canvasWrap {
    width: 100vw;
    height: calc(100vh - 56px);
    overflow: auto;
    background: var(--canvas-background, white);
  }
  #plotSvg {
    display: block;
    background: var(--canvas-background, white);
  }
  .chr {
    fill: var(--chromosome-color, #1a2847);
    rx: 2;
    ry: 2;
  }
  .chr.odd {
    fill: var(--chromosome-odd-color, #152732);
  }
  .link {
    stroke: none;
    pointer-events: all;
    cursor: pointer;
  }
  .link.forward {
    fill: var(--link-forward-color, rgba(180, 180, 180, 0.50));
  }
  .link.reverse {
    fill: var(--link-reverse-color, rgba(214, 120, 95, 0.62));
  }
  .link.thin {
    fill: none;
    pointer-events: stroke;
  }
  .link.forward.thin {
    stroke: var(--link-forward-thin-color, rgba(180, 180, 180, 0.50));
  }
  .link.reverse.thin {
    stroke: var(--link-reverse-thin-color, rgba(214, 120, 95, 0.54));
  }
  .link.svColor {
    stroke: var(--sv-color);
    fill: var(--sv-color);
  }
  .link.svColor.thin {
    stroke: var(--sv-color);
    fill: none;
  }
  .showReversePaf .link[data-reverse-evidence]:not(.alignmentHighlighted):not(.svColor) {
    stroke: var(--reverse-paf-color, #7c3aed) !important;
    fill: var(--reverse-paf-color, #7c3aed) !important;
  }
  .showReversePaf .link.thin[data-reverse-evidence]:not(.alignmentHighlighted):not(.svColor) { fill: none !important; }
  .link.alignmentHighlighted {
    stroke: var(--alignment-highlight, #e68a14) !important;
    fill: var(--alignment-highlight, #e68a14) !important;
    opacity: .96;
  }
  .link.alignmentHighlighted.thin { fill: none !important; }
  .toolbar #alignmentHighlightColor { width: 25px; height: 23px; padding: 1px; cursor: pointer; }

  .chrLabel {
    font-size: 12px;
    fill: var(--text-color, #111827);
    text-anchor: middle;
  }
  .scaleTick {
    stroke: var(--scale-tick-color, #6b7280);
    stroke-width: 0.8;
  }
  .scaleLabel {
    /*
     * At the default 3500-unit canvas width, 32 SVG units print at about
     * 7.3 pt on landscape A4 with the 8 mm page margins below.
     */
    font-size: 32px;
    font-weight: 600;
    fill: var(--scale-label-color, #6b7280);
    text-anchor: middle;
  }
  .globalScaleBar {
    stroke: var(--scale-tick-color, #6b7280);
    stroke-width: 4;
    stroke-linecap: square;
  }
  .globalScaleLabel {
    font-size: 32px;
    font-weight: 600;
    fill: var(--scale-label-color, #6b7280);
  }
  .rowLabel {
    font-size: 60px;
    font-style: italic;
    font-weight: 700;
    fill: var(--row-label-color, #111827);
  }
  .titleText {
    font-size: 23px;
    font-weight: 700;
    fill: var(--title-color, #111827);
    text-anchor: middle;
  }
  .subTitle {
    font-size: 12px;
    fill: var(--subtitle-color, #4b5563);
    text-anchor: middle;
  }
  #tooltip {
    position: fixed;
    z-index: 9999;
    pointer-events: none;
    display: none;
    padding: 6px 8px;
    border-radius: 6px;
    background: var(--tooltip-background, rgba(17, 24, 39, 0.92));
    color: var(--tooltip-text, white);
    font-size: 12px;
    line-height: 1.35;
    white-space: pre-line;
    box-shadow: 0 2px 8px rgba(0,0,0,0.22);
    max-width: 520px;
  }

  #colorPicker {
    position: fixed;
    z-index: 9998;
    display: none;
    padding: 12px;
    border-radius: 10px;
    background: var(--color-picker-background, white);
    box-shadow: 0 4px 20px rgba(0,0,0,0.25);
    border: 1px solid var(--color-picker-border, #e5e7eb);
    width: 340px;
  }
  #colorPicker .cp-title {
    font-size: 12px;
    font-weight: 600;
    margin-bottom: 8px;
    color: #374151;
  }
  #colorPicker .cp-presets {
    display: grid;
    grid-template-columns: repeat(6, 1fr);
    gap: 4px;
    margin-bottom: 10px;
  }
  #colorPicker .cp-swatch {
    width: 40px;
    height: 40px;
    border-radius: 4px;
    cursor: pointer;
    border: 2px solid transparent;
    transition: border-color 0.1s;
  }
  #colorPicker .cp-swatch:hover {
    border-color: #3b82f6;
  }
  #colorPicker .cp-swatch.active {
    border-color: var(--color-picker-active-border, #1d4ed8);
  }
  #colorPicker .cp-row {
    display: flex;
    align-items: center;
    gap: 6px;
    margin-bottom: 6px;
  }
  #colorPicker .cp-row label {
    font-size: 11px;
    color: #6b7280;
    min-width: 36px;
  }
  #colorPicker .cp-row input[type="text"] {
    flex: 1;
    border: 1px solid #d1d5db;
    border-radius: 6px;
    padding: 4px 8px;
    font-size: 12px;
    font-family: monospace;
  }
  #colorPicker .cp-row input[type="color"] {
    width: 30px;
    height: 26px;
    border: none;
    padding: 0;
    cursor: pointer;
  }
  #colorPicker .cp-buttons {
    display: flex;
    gap: 6px;
    margin-top: 8px;
  }
  #colorPicker .cp-buttons button {
    flex: 1;
    border: 1px solid #d1d5db;
    border-radius: 6px;
    padding: 5px 0;
    font-size: 12px;
    cursor: pointer;
    background: #f9fafb;
  }
  #colorPicker .cp-buttons button:hover {
    background: #eef2ff;
  }
  #colorPicker .cp-buttons button.cp-apply {
    background: #3b82f6;
    color: white;
    border-color: #3b82f6;
  }
  #colorPicker .cp-buttons button.cp-apply:hover {
    background: #2563eb;
  }


  #resizeHandle {
    position: fixed;
    right: 0;
    top: 56px;
    bottom: 0;
    width: 14px;
    cursor: ew-resize;
    background: rgba(59, 130, 246, 0.08);
    border-left: 2px solid rgba(59, 130, 246, 0.15);
    z-index: 20;
    transition: background 0.15s, border-color 0.15s;
  }
  #resizeHandle:hover, #resizeHandle.active {
    background: rgba(59, 130, 246, 0.25);
    border-left-color: rgba(59, 130, 246, 0.6);
  }
  #resizeHandle::after {
    content: "⋮⋮";
    position: absolute;
    top: 50%;
    left: 50%;
    transform: translate(-50%, -50%) rotate(90deg);
    font-size: 12px;
    letter-spacing: 2px;
    color: rgba(59, 130, 246, 0.25);
    pointer-events: none;
    transition: color 0.15s;
  }
  #resizeHandle:hover::after, #resizeHandle.active::after {
    color: rgba(59, 130, 246, 0.9);
  }
  @page {
    size: landscape;
    margin: 8mm;
  }
  @media print {
    body {
      background: white;
    }
    .toolbar, #tooltip, .vDragLine {
      display: none !important;
    }
    #canvasWrap {
      overflow: visible !important;
      width: auto !important;
      height: auto !important;
    }
    #plotSvg {
      width: 100% !important;
      height: auto !important;
    }
  }
__CEN_DIALOG_STYLE__
</style>
</head>
<body>
<div class="toolbar">
  <label>Turn genome</label>
  <select id="turnRow">__ROW_OPTIONS__</select>
  <label>Chromosome</label>
  <input id="turnChr" list="turnChrList" placeholder="HiC_scaffold_1 / chr1" size="34"/>
  <datalist id="turnChrList">__DATALIST__</datalist>
  <button onclick="turnChromosome()">Turn</button>
  <button onclick="resetTurn()">Reset turn</button>

  <span class="sep"></span>

  <label>View genome</label>
  <select id="focusRow">
    <option value="auto">auto</option>
    __ROW_OPTIONS__
  </select>
  <label>Focus chromosome(s)</label>
  <input id="focusChr" list="focusChrList" placeholder="Enter one or more chromosomes, separated by commas" size="40"/>
  <datalist id="focusChrList">__DATALIST__</datalist>
  <button onclick="focusChromosome()">View chr(s)</button>
  <button onclick="resetFocus()">Reset view</button>
  <label>Chromosome order <select id="chromosomeOrder">
    <option value="synteny">Auto (synteny)</option>
    <option value="loaded">As loaded</option>
  </select></label>

  <span class="sep"></span>

  <label class="check" id="svColorControl"><input id="svColorMode" type="checkbox" aria-controls="svTypeControls"/> Color links by event type</label>
  <span id="linkColorModeInfo">Links: chromosome and orientation colors</span>
  <label title="Show raw minus-strand PAF alignments without an active event color, including secondary hits">
    <input id="showReversePaf" type="checkbox"/> Reverse PAF links
  </label>
  <input id="reversePafColor" type="color" value="#7c3aed" aria-label="Reverse PAF link color"/>
  <label for="alignmentHighlightColor" title="Click a link to highlight or unhighlight it">
    Link highlight <input id="alignmentHighlightColor" type="color" value="#e68a14" aria-label="Alignment highlight color"/>
  </label>
  <button id="clearAlignmentHighlights" type="button" disabled>Clear highlights</button>
  <span id="svTypeControls" class="svControls"></span>
  <span id="featureControls" class="svControls"></span>
  <a id="complexAtlasLink" hidden>Complex region view</a>
  <a id="centromereAtlasLink" hidden>Centromere details</a>
  <span id="centromereControls" hidden>
    <label class="check"><input id="showCentromeres" type="checkbox" checked/> <span id="centromereLabel">Candidate centromeres</span></label>
  </span>

  <span class="sep"></span>

  <button onclick="exportSvg()">Export SVG</button>
  <button onclick="exportPng()">Export PNG</button>
  <button onclick="exportPdf()">Export PDF</button>
  <button onclick="exportRenderTrace()">Export layout trace</button>
  <span class="sep"></span>
  <label for="canvasWidthInput" style="white-space:nowrap">Canvas width
    <input id="canvasWidthInput" type="number" step="1" inputmode="numeric" style="width:7em"/> px
  </label>
  <button onclick="resetWidth()">Reset width</button>
  <label for="canvasHeightInput" style="white-space:nowrap">Canvas height
    <input id="canvasHeightInput" type="number" step="1" inputmode="numeric" style="width:7em"/> px
  </label>
  <button onclick="resetHeight()">Reset height</button>
</div>

<div id="canvasWrap">
  <svg id="plotSvg" xmlns="http://www.w3.org/2000/svg"></svg>
</div>
<div id="resizeHandle"></div>
<div id="tooltip"></div>
<div id="colorPicker"></div>

<script>
const GENOMES = __GENOMES__;
const BLOCKS = __BLOCKS__;
const SV_EVENTS = __SV_EVENTS__;
const INIT_TURNS = __INIT_TURNS__;
const CONFIG = __CONFIG__;
const ORIGINAL_WIDTH = CONFIG.width;
const ORIGINAL_HEIGHT = CONFIG.height;
const ORIGINAL_ROW_YS = CONFIG.rowYs.slice();
const COLOR_CONFIG = CONFIG.colors || {};

function cfgColor(key, fallback) {
  return COLOR_CONFIG[key] || fallback;
}

function chromosomePalette() {
  const fromConfig = COLOR_CONFIG.chromosome_color_palette || COLOR_CONFIG.chromosomeColorPalette || COLOR_CONFIG.chromosome_color_presets || COLOR_CONFIG.chromosomeColorPresets || [];
  const usable = Array.isArray(fromConfig) ? fromConfig.filter(Boolean) : [];
  return usable.length ? usable : ["#6AA861", "#A7BB89", "#E6826C", "#F0CD9B", "#F5A087", "#A4D3C8", "#7475BD", "#AE002E"];
}

function normalizeHexColor(color) {
  if (!color || typeof color !== "string") return null;
  const value = color.trim();
  const short = /^#([0-9a-f]{3})$/i.exec(value);
  if (short) return "#" + short[1].split("").map(ch => ch + ch).join("");
  return /^#[0-9a-f]{6}$/i.test(value) ? value : null;
}

function hexToRgba(color, alpha) {
  const hex = normalizeHexColor(color);
  if (!hex) return color || cfgColor("link_forward", "rgba(106, 168, 97, 0.34)");
  const r = parseInt(hex.slice(1, 3), 16);
  const g = parseInt(hex.slice(3, 5), 16);
  const b = parseInt(hex.slice(5, 7), 16);
  return `rgba(${r}, ${g}, ${b}, ${alpha})`;
}

function cfgSvColors() {
  const base = {
    SYN: "#b0b0b0",
    INV: "#dc2626",
    FRAG_INV: "#f97316", INV_LIKE: "#007c91",
    FUSION: "#dc2626",
    PARTNER_SWITCH: "#bd2828",
    RECIPROCAL_TRANSLOCATION_LIKE: "#8a4900",
    TRANS: "#dc2626",
    INS: "#16a34a",
    DEL: "#f59e0b",
    INS_DEL: "#0d9488",
    OTHER: "#64748b"
  };
  return Object.assign(base, COLOR_CONFIG.sv_colors || COLOR_CONFIG.svColors || {});
}

function applyConfiguredCssColors() {
  const root = document.documentElement;
  const cssMap = {
    "page_background": "--page-background",
    "text_color": "--text-color",
    "toolbar_background": "--toolbar-background",
    "toolbar_label": "--toolbar-label",
    "toolbar_border": "--toolbar-border",
    "toolbar_button_background": "--toolbar-button-background",
    "toolbar_button_hover": "--toolbar-button-hover",
    "canvas_background": "--canvas-background",
    "chromosome": "--chromosome-color",
    "chromosome_odd": "--chromosome-odd-color",
    "link_forward": "--link-forward-color",
    "link_reverse": "--link-reverse-color",
    "link_forward_thin": "--link-forward-thin-color",
    "link_reverse_thin": "--link-reverse-thin-color",
    "scale_tick": "--scale-tick-color",
    "scale_label": "--scale-label-color",
    "row_label": "--row-label-color",
    "title": "--title-color",
    "subtitle": "--subtitle-color",
    "tooltip_background": "--tooltip-background",
    "tooltip_text": "--tooltip-text",
    "color_picker_background": "--color-picker-background",
    "color_picker_border": "--color-picker-border",
    "color_picker_active_border": "--color-picker-active-border"
  };
  for (const [key, cssVar] of Object.entries(cssMap)) {
    if (COLOR_CONFIG[key]) root.style.setProperty(cssVar, COLOR_CONFIG[key]);
  }
}

applyConfiguredCssColors();

let turned = INIT_TURNS.map(x => new Set(x));
let focus = [];  // [{row: number, chrs: ["chr1", ...]}, ...]
let svColorMode = false;

function updateChromDatalist(selectId, datalistId) {
  const rowIdx = parseInt(document.getElementById(selectId).value);
  const datalist = document.getElementById(datalistId);
  if (isNaN(rowIdx) || !GENOMES[rowIdx]) {
    // show all
    const allChr = sortedUniqChr();
    datalist.innerHTML = allChr.map(c => '<option value="' + c + '">').join("\n");
    return;
  }
  const chrs = GENOMES[rowIdx].records.map(r => r.seq_id);
  const sorted = [...new Set(chrs)].sort(naturalSort);
  datalist.innerHTML = sorted.map(c => '<option value="' + c + '">').join("\n");
}

function sortedUniqChr() {
  const all = {};
  for (const g of GENOMES) for (const r of g.records) all[r.seq_id] = 1;
  return Object.keys(all).sort(naturalSort);
}

function naturalSort(a, b) { return a.localeCompare(b, undefined, {numeric: true}); }

document.getElementById("turnRow").addEventListener("change", function() { updateChromDatalist("turnRow", "turnChrList"); });
document.getElementById("focusRow").addEventListener("change", function() { updateChromDatalist("focusRow", "focusChrList"); });
// Init on load
updateChromDatalist("turnRow", "turnChrList");
updateChromDatalist("focusRow", "focusChrList");

let visibleSvTypes = new Set();

const svg = document.getElementById("plotSvg");
const reversePaf = document.getElementById("showReversePaf");
reversePaf.checked = CONFIG.showReversePaf === true;
svg.classList.toggle("showReversePaf", reversePaf.checked);
reversePaf.addEventListener("change", e => {
  svg.classList.toggle("showReversePaf", e.target.checked);
});
document.getElementById("reversePafColor").addEventListener("input", e => {
  svg.style.setProperty("--reverse-paf-color", e.target.value);
});
const highlightedAlignments = new Set();
const extraInversionLinks = CONFIG.inversionEvidenceLinks || [];
const alignmentIndex = new Map([...BLOCKS, ...extraInversionLinks].map((block, index) => [block, index]));
const highlightColor = document.getElementById("alignmentHighlightColor");
const clearHighlights = document.getElementById("clearAlignmentHighlights");
highlightColor.addEventListener("input", () => svg.style.setProperty("--alignment-highlight", highlightColor.value));
clearHighlights.addEventListener("click", () => {
  highlightedAlignments.clear();
  draw();
});

function toggleAlignmentHighlight(block, path) {
  const hadFocus = document.activeElement === path;
  if (highlightedAlignments.has(block)) highlightedAlignments.delete(block);
  else highlightedAlignments.add(block);
  draw();
  if (hadFocus) svg.querySelector(`[data-alignment-index="${alignmentIndex.get(block)}"]`)?.focus({preventScroll:true});
}

const tooltip = document.getElementById("tooltip");

const SV_COLORS = cfgSvColors();
const CEN = CONFIG.centromeres || {};
for (const [id,page] of [["complexAtlasLink", CEN.complexPage], ["centromereAtlasLink", CEN.detailPage]]) {
  const a=document.getElementById(id);
  if (localCentromerePage(page)) { a.href=page; a.hidden=false; }
}
if (CEN.label) document.getElementById("centromereLabel").textContent = CEN.label;
const CEN_COLORS = COLOR_CONFIG.centromere || {};
const CEN_MARKER = CEN_COLORS.marker || "#FFD43B";
const CEN_LINK = CEN_COLORS.link || "#BD1264";
const cenToggle = document.getElementById("showCentromeres");
cenToggle.addEventListener("change", draw);

function svTypeOfBlock(b) {
  // Presentation normality never asserts biological absence of SV.
  if (b.displayStatus !== "sv" || !["CANDIDATE","TYPE_SUPPORTED"].includes(String(b.assessmentStatus || "").toUpperCase())) return "UNCLASSIFIED";
  const kind = String(b.displayType || b.svType || "UNCLASSIFIED").toUpperCase();
  const proof = b.svDisplayEvidence;
  const r = proof?.record;
  const key = [b.pair,b.upper,b.upperStart,b.upperEnd,b.lower,b.lowerStart,b.lowerEnd,b.strand];
  if (!r || !Array.isArray(proof.supportKey) || key.some((v,i) => v == null || v !== proof.supportKey[i]) || proof.supportKey.length !== key.length) return "UNCLASSIFIED";
  if (!["INV","FRAG_INV","INV_LIKE","INS","DEL"].includes(kind) || String(r.type || "").toUpperCase() !== kind || String(b.svType || "").toUpperCase() !== kind) return "UNCLASSIFIED";
  const status = String(r.status || "").toUpperCase();
  if (status !== String(b.assessmentStatus || "").toUpperCase()) return "UNCLASSIFIED";
  const legacyInv = kind === "INV" && status === "CANDIDATE" && r.evidence?.reason === "bracketed_reverse_chain" && r.evidence?.mapping_scope === "retained_anchors_only";
  const directionalGithub = ["INV","FRAG_INV"].includes(kind) && status === "CANDIDATE" && r.evidence?.reason === "github_direction_vote"
    && r.evidence?.source === "github_direction_vote" && r.evidence?.formal_call === false;
  const nativePafDirect = kind === "INV" && status === "CANDIDATE" && r.evidence?.reason === "native_paf_strand_direct"
    && r.evidence?.source === "native_paf_strand_direct" && r.evidence?.direction_basis === "raw_paf_column5"
    && r.evidence?.formal_call === false;
  const typed = status === "TYPE_SUPPORTED" && r.formal_call === true;
  const screened = kind === "INV_LIKE" && status === "CANDIDATE" && r.evidence?.reason === "bracketed_primary_core"
    && r.evidence?.mapping_scope === "retained_anchors_only" && r.evidence?.formal_call === false;
  const verified = kind === "INV" && status === "CANDIDATE" && r.evidence?.reason === "sequence_verified_reverse_gap" && r.evidence?.mapping_scope === "bracketed_assembly_sequences";
  return legacyInv || directionalGithub || nativePafDirect || verified || screened || (typed && kind !== "INV_LIKE") ? kind : "UNCLASSIFIED";
}

function svDisplayFamily(type) {
  return type === "FRAG_INV" ? "INV" : type;
}

function svColor(type) {
  return SV_COLORS[type] || SV_COLORS.OTHER;
}

function collectSvTypes() {
  const preferred = ["UNCLASSIFIED", "SYN", "INV", "PARTNER_SWITCH", "RECIPROCAL_TRANSLOCATION_LIKE",
    "FUSION", "TRANS", "INS", "DEL", "INS_DEL"];
  const found = new Set([...BLOCKS, ...extraInversionLinks].map(b => svDisplayFamily(svTypeOfBlock(b))));
  const ordered = preferred.filter(x => found.has(x));
  Array.from(found).sort().forEach(x => {
    if (!ordered.includes(x)) ordered.push(x);
  });
  return ordered.length ? ordered : ["SYN"];
}

function fmtBp(x) {
  x = Number(x);
  if (x >= 1e9) return (x / 1e9).toFixed(2) + " Gb";
  if (x >= 1e6) return (x / 1e6).toFixed(2) + " Mb";
  if (x >= 1e3) return (x / 1e3).toFixed(2) + " kb";
  return Math.round(x) + " bp";
}

function fmtInt(x) {
  return Math.round(Number(x)).toLocaleString("en-US");
}

function invertStrand(s) {
  return s === "+" ? "-" : "+";
}

function clearSvg() {
  while (svg.firstChild) svg.removeChild(svg.firstChild);
}

function makeSvgEl(tag, attrs) {
  const el = document.createElementNS("http://www.w3.org/2000/svg", tag);
  for (const [k, v] of Object.entries(attrs || {})) {
    if (k === "text") el.textContent = v;
    else el.setAttribute(k, v);
  }
  return el;
}

function showTip(html, event) {
  tooltip.innerHTML = html;
  positionTip(event);
}

function positionTip(event) {
  tooltip.style.display = "block";
  tooltip.style.left = (event.clientX + 12) + "px";
  tooltip.style.top = (event.clientY + 12) + "px";
}

function hideTip() {
  tooltip.style.display = "none";
}

function buildLayout(records, turnedSet, x0, width) {
  if (!records || records.length === 0) return {};
  const totalLen = records.reduce((s, r) => s + r.length, 0);
  const gap = totalLen * CONFIG.gapRatio;
  const total = totalLen + gap * Math.max(0, records.length - 1);

  let cursor = 0;
  const layout = {};

  for (const r of records) {
    const a = x0 + (cursor / total) * width;
    const b = x0 + ((cursor + r.length) / total) * width;

    layout[r.seq_id] = {
      x0: a,
      x1: b,
      len: r.length,
      reversed: turnedSet.has(r.seq_id)
    };

    cursor += r.length + gap;
  }

  return layout;
}

function dominantUppersForLower(pairIndex, lowerSeqId, prevLayout) {
  if (!prevLayout || pairIndex === undefined || pairIndex === null) return [];
  const uppers = [];
  for (const key of (CONFIG.dominantChrPairKeys || [])) {
    if (Number(key[0]) !== Number(pairIndex)) continue;
    if (String(key[2]) !== String(lowerSeqId)) continue;
    if (prevLayout[key[1]] && !uppers.includes(key[1])) uppers.push(key[1]);
  }
  uppers.sort((a, b) => ((prevLayout[a].x0 + prevLayout[a].x1) / 2) - ((prevLayout[b].x0 + prevLayout[b].x1) / 2));
  return uppers;
}

function placementPairKey(pair, upper, lower) {
  return JSON.stringify([Number(pair), String(upper), String(lower)]);
}

const placementSupport = new Map();
for (const block of BLOCKS) {
  const length = Number(block.alnLen);
  if (!Number.isFinite(length) || length <= 0) continue;
  const key = placementPairKey(block.pair, block.upper, block.lower);
  placementSupport.set(key, (placementSupport.get(key) || 0) + length);
}

function buildSyntenyLayout(rowIndex, previousRowIndex, records, turnedSet, x0, width, prevLayout) {
  const baseLayout = buildLayout(records, turnedSet, x0, width);
  if (!records || records.length === 0 || !prevLayout || Number(rowIndex) !== Number(previousRowIndex) + 1) {
    return baseLayout;
  }

  const intervals = [];
  const minGap = Math.max(4, width * 0.003);
  const leftBound = x0;
  const rightBound = x0 + width;

  records.forEach((r, idx) => {
    const base = baseLayout[r.seq_id];
    if (!base) return;
    const chrWidth = Math.max(1, base.x1 - base.x0);
    let center = (base.x0 + base.x1) / 2;
    const uppers = dominantUppersForLower(previousRowIndex, r.seq_id, prevLayout);
    if (uppers.length) {
      // Use the strongest visible partner for placement only; retain all links.
      let best = null, bestLength = 0;
      for (const upper of uppers) {
        const length = placementSupport.get(placementPairKey(previousRowIndex, upper, r.seq_id)) || 0;
        if (length > bestLength) {
          best = prevLayout[upper];
          bestLength = length;
        }
      }
      center = best
        ? (best.x0 + best.x1) / 2
        : uppers.reduce((sum, upper) => sum + (prevLayout[upper].x0 + prevLayout[upper].x1) / 2, 0) / uppers.length;
    }
    intervals.push({
      seq_id: r.seq_id,
      idx,
      len: r.length,
      reversed: turnedSet.has(r.seq_id),
      width: chrWidth,
      center,
      dominant: uppers.length > 0
    });
  });

  intervals.sort((a, b) => {
    if (Math.abs(a.center - b.center) > 0.001) return a.center - b.center;
    if (a.dominant !== b.dominant) return a.dominant ? -1 : 1;
    return a.idx - b.idx;
  });

  let cursor = leftBound;
  for (const item of intervals) {
    item.x0 = Math.max(item.center - item.width / 2, cursor);
    item.x1 = item.x0 + item.width;
    cursor = item.x1 + minGap;
  }

  const overflow = intervals.length ? intervals[intervals.length - 1].x1 - rightBound : 0;
  if (overflow > 0) {
    for (let i = intervals.length - 1; i >= 0; i--) {
      intervals[i].x0 -= overflow;
      intervals[i].x1 -= overflow;
    }
  }

  cursor = leftBound;
  for (const item of intervals) {
    if (item.x0 < cursor) {
      const shift = cursor - item.x0;
      item.x0 += shift;
      item.x1 += shift;
    }
    cursor = item.x1 + minGap;
  }

  const layout = {};
  for (const item of intervals) {
    layout[item.seq_id] = {
      x0: item.x0,
      x1: item.x1,
      len: item.len,
      reversed: item.reversed
    };
  }
  return layout;
}

const overviewExtraWidth = 660, overviewExtraGap = 55;
function buildOverviewLayout(rowIndex, previousRowIndex, records, turnedSet, x0, width, prevLayout) {
  const original = records.filter(r => !r.overviewOnly);
  const active = document.getElementById("chromosomeOrder")?.value;
  const previous = prevLayout && Object.fromEntries(Object.entries(prevLayout).filter(([,r]) => !r.overviewOnly));
  const layout = active === "loaded"
    ? buildLayout(original, turnedSet, x0, width)
    : buildSyntenyLayout(rowIndex, previousRowIndex, original, turnedSet, x0, width, previous);
  // Added annotation-only scaffolds occupy a separate panel; legacy coordinates stay fixed.
  const extras = records.filter(r => r.overviewOnly);
  if (extras.length) {
    for (const [id, item] of Object.entries(buildLayout(extras, turnedSet, CONFIG.width + overviewExtraGap, overviewExtraWidth))) {
      layout[id] = {...item, overviewOnly: true};
    }
  }
  return layout;
}

function mapX(layout, chr, bp) {
  const item = layout[chr];
  if (!item) return null;

  bp = Math.max(0, Math.min(bp, item.len));
  let frac = item.len > 0 ? bp / item.len : 0;
  if (item.reversed) frac = 1 - frac;

  return item.x0 + frac * (item.x1 - item.x0);
}

function blockIntervalX(layout, chr, start, end, alnLen) {
  const item = layout[chr];
  if (!item) return null;

  const x1 = mapX(layout, chr, start);
  const x2 = mapX(layout, chr, end);
  if (x1 === null || x2 === null) return null;

  const chrWidth = Math.max(1, Math.abs(item.x1 - item.x0));
  const blockFrac = item.len > 0 ? Math.min(1, Math.max(0, Number(alnLen || 0) / item.len)) : 0;
  const blockWidth = Math.max(1.2, chrWidth * blockFrac);
  const center = (x1 + x2) / 2;
  const left = Math.max(Math.min(item.x0, item.x1), center - blockWidth / 2);
  const right = Math.min(Math.max(item.x0, item.x1), center + blockWidth / 2);

  return {
    left: Math.min(left, right),
    right: Math.max(left, right),
    frac: blockFrac
  };
}

function linkPath(x1, y1, x2, y2, reverse) {
  const midY = (y1 + y2) / 2;
  const bend = CONFIG.curvature * (reverse ? -1 : 1);
  const c1x = x1;
  const c1y = midY + bend;
  const c2x = x2;
  const c2y = midY - bend;
  return `M ${x1.toFixed(2)} ${y1.toFixed(2)} C ${c1x.toFixed(2)} ${c1y.toFixed(2)}, ${c2x.toFixed(2)} ${c2y.toFixed(2)}, ${x2.toFixed(2)} ${y2.toFixed(2)}`;
}

function ribbonPath(u1, u2, y1, l1, l2, y2, reverse) {
  const midY = (y1 + y2) / 2;
  const bend = CONFIG.curvature * (reverse ? -1 : 1);
  const topC1y = midY + bend;
  const topC2y = midY - bend;
  const botC1y = midY - bend;
  const botC2y = midY + bend;
  return (
    `M ${u1.toFixed(2)} ${y1.toFixed(2)} ` +
    `C ${u1.toFixed(2)} ${topC1y.toFixed(2)}, ${l1.toFixed(2)} ${topC2y.toFixed(2)}, ${l1.toFixed(2)} ${y2.toFixed(2)} ` +
    `L ${l2.toFixed(2)} ${y2.toFixed(2)} ` +
    `C ${l2.toFixed(2)} ${botC1y.toFixed(2)}, ${u2.toFixed(2)} ${botC2y.toFixed(2)}, ${u2.toFixed(2)} ${y1.toFixed(2)} Z`
  );
}

function strokeWidth(alnLen) {
  const v = 0.55 + Math.log10(Math.max(alnLen, 1000) / 1000) * 0.42;
  return Math.max(CONFIG.minLineWidth, Math.min(CONFIG.maxLineWidth, v));
}

function drawText(x, y, text, className, anchor="middle") {
  const t = makeSvgEl("text", {x, y, class: className, "text-anchor": anchor});
  const parts = String(text).split("\n");
  parts.forEach((p, i) => {
    const span = makeSvgEl("tspan", {
      x,
      dy: i === 0 ? 0 : 15,
      text: p
    });
    t.appendChild(span);
  });
  svg.appendChild(t);
}


/* ====== Chromosome Color Picker ====== */
const chrColors = {};  // key: "rowIndex:seq_id" -> color string
const deletedChrs = new Set();  // key: "rowIndex:seq_id" -> hidden chromosome
let propagatedChrColors = null;
let cpTarget = null;   // {rowIndex, seq_id, rect}

function chrColorKey(rowIndex, seqId) { return rowIndex + ":" + seqId; }
function isChrDeleted(rowIndex, seqId) { return deletedChrs.has(chrColorKey(rowIndex, seqId)); }
function chrPairKey(pair, upper, lower) { return [pair, upper, lower].join("||"); }
const DOMINANT_CHR_PAIR_SET = new Set((CONFIG.dominantChrPairKeys || []).map(k => chrPairKey(k[0], k[1], k[2])));
function isDominantChrPairBlock(block) { return DOMINANT_CHR_PAIR_SET.has(chrPairKey(block.pair, block.upper, block.lower)); }

function computePropagatedChrColors() {
  const colors = {};
  const palette = chromosomePalette();
  if (!GENOMES.length) return colors;

  (GENOMES[0].records || []).forEach((record, idx) => {
    colors[chrColorKey(0, record.seq_id)] = palette[idx % palette.length];
  });

  for (let pairIndex = 0; pairIndex < GENOMES.length - 1; pairIndex++) {
    const upperRow = pairIndex;
    const lowerRow = pairIndex + 1;
    const lowerRecords = (GENOMES[lowerRow] && GENOMES[lowerRow].records) || [];
    const scores = new Map();

    BLOCKS.forEach(block => {
      if (block.pair !== pairIndex) return;
      const upper = block.upper;
      const lower = block.lower;
      if (!upper || !lower) return;
      const len = Number(block.alnLen || block.upperEnd - block.upperStart || block.lowerEnd - block.lowerStart || 1) || 1;
      if (!scores.has(lower)) scores.set(lower, new Map());
      const byUpper = scores.get(lower);
      byUpper.set(upper, (byUpper.get(upper) || 0) + len);
    });

    lowerRecords.forEach((record, idx) => {
      const lower = record.seq_id;
      const byUpper = scores.get(lower);
      let bestUpper = null;
      let bestScore = -1;
      if (byUpper) {
        byUpper.forEach((score, upper) => {
          if (score > bestScore) {
            bestScore = score;
            bestUpper = upper;
          }
        });
      }
      const inherited = bestUpper ? colors[chrColorKey(upperRow, bestUpper)] : null;
      colors[chrColorKey(lowerRow, lower)] = inherited || palette[idx % palette.length];
    });
  }
  return colors;
}

function getPropagatedChrColors() {
  if (!propagatedChrColors) propagatedChrColors = computePropagatedChrColors();
  return propagatedChrColors;
}

function autoChrColor(rowIndex, seqId) {
  return getPropagatedChrColors()[chrColorKey(rowIndex, seqId)] || chromosomePalette()[0];
}

function displayChrColor(rowIndex, seqId) {
  return chrColors[chrColorKey(rowIndex, seqId)] || autoChrColor(rowIndex, seqId);
}

function linkColorForBlock(block, visual, wide) {
    const svType = svDisplayFamily(svTypeOfBlock(block));
  if (visual === "-" || svType === "INV" || svType === "FRAG_INV") {
    return cfgColor("inversion_link_color", cfgColor(wide ? "link_reverse" : "link_reverse_thin", "rgba(156, 163, 175, 0.62)"));
  }
  const base = displayChrColor(block.pair || 0, block.upper);
  return hexToRgba(base, wide ? 0.30 : 0.58);
}

function showColorPicker(event, rowIndex, seqId) {
  event.stopPropagation();
  const cp = document.getElementById("colorPicker");
  cpTarget = {rowIndex, seqId};
  const currentColor = displayChrColor(rowIndex, seqId);

  const presets = chromosomePalette();

  let html = `<div class="cp-title">${seqId}</div>`;
  html += '<div class="cp-presets">';
  for (const c of presets) {
    const active = c === currentColor ? ' active' : '';
    html += `<div class="cp-swatch${active}" style="background:${c}" data-color="${c}" onclick="selectPresetColor(this,'${c}')"></div>`;
  }
  html += '</div>';
  html += '<div class="cp-row">';
  html += `<input type="color" id="cpNative" value="${currentColor}" onchange="syncColorFromNative()"/>`;
  html += `<input type="text" id="cpInput" value="${currentColor}" placeholder="#dc2626 or 220,38,38" oninput="syncColorFromInput()"/>`;
  html += '</div>';
  html += '<div class="cp-buttons">';
  html += '<button onclick="resetChrColor()">Reset color</button>';
  html += '<button onclick="hideColorPicker()">Cancel</button>';
  html += '<button class="cp-apply" onclick="applyChrColor()">Apply</button>';
  html += '</div>';
  html += '<div class="cp-buttons">';
  html += '<button onclick="deleteChrFromView()">Delete chromosome</button>';
  html += '</div>';

  cp.innerHTML = html;
  cp.style.display = "block";

  // Position near click
  let left = event.clientX + 12;
  let top = event.clientY + 12;
  if (left + 220 > window.innerWidth) left = event.clientX - 220;
  if (top + 280 > window.innerHeight) top = event.clientY - 280;
  cp.style.left = left + "px";
  cp.style.top = top + "px";
}

function hideColorPicker() {
  document.getElementById("colorPicker").style.display = "none";
  cpTarget = null;
}

function selectPresetColor(el, color) {
  document.querySelectorAll("#colorPicker .cp-swatch").forEach(s => s.classList.remove("active"));
  el.classList.add("active");
  document.getElementById("cpNative").value = color;
  document.getElementById("cpInput").value = color;
}

function syncColorFromNative() {
  document.getElementById("cpInput").value = document.getElementById("cpNative").value;
}

function syncColorFromInput() {
  const val = document.getElementById("cpInput").value.trim();
  // Try HEX
  if (/^#[0-9a-fA-F]{6}$/.test(val)) {
    document.getElementById("cpNative").value = val;
    return;
  }
  // Try RGB: "220,38,38" or "220, 38, 38"
  const m = val.match(/^(\d{1,3}),\s*(\d{1,3}),\s*(\d{1,3})$/);
  if (m) {
    const hex = "#" + [m[1],m[2],m[3]].map(x => parseInt(x).toString(16).padStart(2,"0")).join("");
    document.getElementById("cpNative").value = hex;
  }
}

function hexToRgbStr(hex) {
  const m = hex.match(/^#([0-9a-fA-F]{2})([0-9a-fA-F]{2})([0-9a-fA-F]{2})$/);
  if (!m) return "";
  return `${parseInt(m[1],16)},${parseInt(m[2],16)},${parseInt(m[3],16)}`;
}

function applyChrColor() {
  if (!cpTarget) return;
  const color = document.getElementById("cpInput").value;
  if (/^#[0-9a-fA-F]{6}$/.test(color)) {
    chrColors[chrColorKey(cpTarget.rowIndex, cpTarget.seqId)] = color;
    draw();
  }
  hideColorPicker();
}

function resetChrColor() {
  if (!cpTarget) return;
  delete chrColors[chrColorKey(cpTarget.rowIndex, cpTarget.seqId)];
  draw();
  hideColorPicker();
}

function deleteChrFromView() {
  if (!cpTarget) return;
  deletedChrs.add(chrColorKey(cpTarget.rowIndex, cpTarget.seqId));
  draw();
  hideColorPicker();
}

// Close picker on outside click
document.addEventListener("click", function(e) {
  const cp = document.getElementById("colorPicker");
  if (cp.style.display === "block" && !cp.contains(e.target)) {
    hideColorPicker();
  }
});

function drawChromosomes(records, layout, y, rowIndex) {
  const barH = CONFIG.barHeight;
  for (const r of records) {
    const item = layout[r.seq_id];

    const rectColor = displayChrColor(rowIndex, r.seq_id);
    const rectAttrs = {
      x: item.x0,
      y: y - barH / 2,
      width: Math.max(1, item.x1 - item.x0),
      height: barH,
      class: "chr",
      style: "fill:" + rectColor
    };
    const rect = makeSvgEl("rect", rectAttrs);

    rect.addEventListener("click", (event) => {
      showColorPicker(event, rowIndex, r.seq_id);
    });
    rect.addEventListener("mousemove", (event) => {
      const pt = svg.createSVGPoint();
      pt.x = event.clientX;
      pt.y = event.clientY;
      const loc = pt.matrixTransform(svg.getScreenCTM().inverse());
      let frac = (loc.x - item.x0) / Math.max(1, item.x1 - item.x0);
      frac = Math.max(0, Math.min(1, frac));
      const bp = item.reversed ? Math.round((1 - frac) * r.length) : Math.round(frac * r.length);
      showTip(`genome: ${GENOMES[rowIndex].label}<br>chr: ${r.seq_id}<br>pos: ${fmtInt(bp)} bp`, event);
    });
    rect.addEventListener("mouseleave", hideTip);

    svg.appendChild(rect);

    const flip = item.reversed ? " ↢" : "";
    const labelY = y - 38;
    // drawText((item.x0 + item.x1) / 2, labelY, `${r.seq_id}${flip}\n${fmtBp(r.length)}`, "chrLabel");

    // Keep an unlabeled local scale under every chromosome.
    drawChromosomeScaleTicks(item, r.length, y + barH / 2);
  }
}

function drawChromosomeScaleTicks(item, chrLen, baseY) {
  const chrWidth = Math.abs(item.x1 - item.x0);
  if (chrWidth < 12 || Number(chrLen) <= 0) return;

  const bpPerPixel = chrLen / chrWidth;
  const targetBp = bpPerPixel * 100;
  const niceSteps = [100000, 200000, 500000, 1000000, 2000000, 5000000,
                     10000000, 20000000, 50000000, 100000000, 200000000,
                     500000000];
  let step = niceSteps[niceSteps.length - 1];
  for (const candidate of niceSteps) {
    if (candidate >= targetBp) {
      step = candidate;
      break;
    }
  }

  const tickH = 9;
  const numTicks = Math.floor(chrLen / step);
  for (let i = 0; i <= numTicks; i++) {
    const frac = (i * step) / chrLen;
    const x = item.x0 + frac * (item.x1 - item.x0);
    svg.appendChild(makeSvgEl("line", {
      x1: x, y1: baseY + 2,
      x2: x, y2: baseY + 2 + tickH,
      class: "scaleTick"
    }));
  }

  svg.appendChild(makeSvgEl("line", {
    x1: item.x0, y1: baseY + 2,
    x2: item.x1, y2: baseY + 2,
    class: "scaleTick"
  }));
}

function drawGlobalScaleBar(layout, records, y) {
  const scaleBp = 50000000;
  let pixelsPerBp = null;

  for (const record of (records || [])) {
    const item = layout[record.seq_id];
    if (!item || Number(record.length) <= 0) continue;
    pixelsPerBp = Math.abs(item.x1 - item.x0) / Number(record.length);
    if (Number.isFinite(pixelsPerBp) && pixelsPerBp > 0) break;
  }
  if (!pixelsPerBp) return;

  // The bar follows the exact scale of the first visible genome row.
  const scaleWidth = scaleBp * pixelsPerBp;
  const centerX = (CONFIG.marginLeft + CONFIG.width - CONFIG.marginRight) / 2;
  const x0 = centerX - scaleWidth / 2;
  const x1 = centerX + scaleWidth / 2;
  const tickH = 14;

  svg.appendChild(makeSvgEl("line", {
    x1: x0, y1: y,
    x2: x1, y2: y,
    class: "globalScaleBar"
  }));
  const scaleTicks = [
    {bp: 0, label: "0", anchor: "end", labelY: y + 38},
    {bp: 10000000, label: "10 Mb", anchor: "middle", labelY: y - 18},
    {bp: 50000000, label: "50 Mb", anchor: "start", labelY: y + 38}
  ];
  for (const tick of scaleTicks) {
    const x = x0 + (tick.bp / scaleBp) * scaleWidth;
    svg.appendChild(makeSvgEl("line", {
      x1: x, y1: y - tickH / 2,
      x2: x, y2: y + tickH / 2,
      class: "globalScaleBar"
    }));

    const label = makeSvgEl("text", {
      x: x,
      y: tick.labelY,
      class: "globalScaleLabel",
      "text-anchor": tick.anchor
    });
    label.textContent = tick.label;
    svg.appendChild(label);
  }
}

function drawLinks(layouts, blocks, rowYByOriginal) {
  const evidenceBlocks = svColorMode ? blocks.concat(extraInversionLinks) : blocks;
  const visibleBlocks = evidenceBlocks.filter(b => visibleSvTypes.has(svDisplayFamily(svTypeOfBlock(b))));
  const wideThreshold = Number(CONFIG.wideRibbonThreshold || 300);
  const chrPairCounts = new Map();
  for (const b of visibleBlocks) {
    const key = chrPairKey(b.pair, b.upper, b.lower);
    chrPairCounts.set(key, (chrPairCounts.get(key) || 0) + 1);
  }
  const dominantRibbonByUpper = new Map();
  const dominantRibbonByLower = new Map();
  for (const b of visibleBlocks) {
    if (!isDominantChrPairBlock(b)) continue;
    const count = chrPairCounts.get(chrPairKey(b.pair, b.upper, b.lower)) || 0;
    const isRibbon = count < wideThreshold;
    dominantRibbonByUpper.set(chrPairKey(b.pair, b.upper, ""), isRibbon);
    dominantRibbonByLower.set(chrPairKey(b.pair, "", b.lower), isRibbon);
  }
  function blockUsesWideRibbon(block) {
    const count = chrPairCounts.get(chrPairKey(block.pair, block.upper, block.lower)) || 0;
    if (isDominantChrPairBlock(block)) return count < wideThreshold;
    const upperKey = chrPairKey(block.pair, block.upper, "");
    if (dominantRibbonByUpper.has(upperKey)) {
      return dominantRibbonByUpper.get(upperKey) && count < wideThreshold;
    }
    const lowerKey = chrPairKey(block.pair, "", block.lower);
    if (dominantRibbonByLower.has(lowerKey)) {
      return dominantRibbonByLower.get(lowerKey) && count < wideThreshold;
    }
    return false;
  }
  clearHighlights.disabled = !highlightedAlignments.size;
  const sorted = visibleBlocks.slice().sort((a, b) => {
    const emphasis = Number(highlightedAlignments.has(a)) - Number(highlightedAlignments.has(b));
    if (emphasis) return emphasis;
    const aw = blockUsesWideRibbon(a);
    const bw = blockUsesWideRibbon(b);
    if (aw !== bw) return aw ? -1 : 1;
    return aw ? a.alnLen - b.alnLen : b.alnLen - a.alnLen;
  });

  for (const b of sorted) {
    const useWideRibbon = blockUsesWideRibbon(b);
    const upperRow = b.pair;
    const lowerRow = b.pair + 1;

    const upperLayout = layouts[upperRow];
    const lowerLayout = layouts[lowerRow];

    if (!upperLayout || !lowerLayout) continue;
    if (!(b.upper in upperLayout) || !(b.lower in lowerLayout)) continue;

    const upperRev = upperLayout[b.upper].reversed;
    const lowerRev = lowerLayout[b.lower].reversed;

    let visual = b.strand;
    if ((upperRev && !lowerRev) || (!upperRev && lowerRev)) visual = invertStrand(visual);

    const ux1 = mapX(upperLayout, b.upper, b.upperStart);
    const ux2 = mapX(upperLayout, b.upper, b.upperEnd);
    const lx1 = mapX(lowerLayout, b.lower, b.lowerStart);
    const lx2 = mapX(lowerLayout, b.lower, b.lowerEnd);
    if (ux1 === null || ux2 === null || lx1 === null || lx2 === null) continue;

    if (rowYByOriginal[upperRow] === undefined || rowYByOriginal[lowerRow] === undefined) continue;
    const y1 = rowYByOriginal[upperRow] + CONFIG.barHeight / 2;
    const y2 = rowYByOriginal[lowerRow] - CONFIG.barHeight / 2;
    let pathAttrs;
    let upperFillText = "";
    let lowerFillText = "";
    const rawSvType = svTypeOfBlock(b);
    const svType = svDisplayFamily(rawSvType);
    const autoLinkColor = linkColorForBlock(b, visual, useWideRibbon);
    const useSVColor = svColorMode && svType !== "UNCLASSIFIED";
    const ribbonStyle = useSVColor
      ? {"style": `--sv-color: ${svColor(svType)}`}
      : {"style": `fill:${autoLinkColor};stroke:${autoLinkColor}`};
    const thinStyle = useSVColor
      ? {"style": `--sv-color: ${svColor(svType)};fill:none`}
      : {"style": `fill:none;stroke:${autoLinkColor}`};

    if (useWideRibbon) {
      const upperInterval = blockIntervalX(upperLayout, b.upper, b.upperStart, b.upperEnd, b.alnLen);
      const lowerInterval = blockIntervalX(lowerLayout, b.lower, b.lowerStart, b.lowerEnd, b.alnLen);
      if (upperInterval === null || lowerInterval === null) continue;
      const lowerA = visual === "-" ? lowerInterval.right : lowerInterval.left;
      const lowerB = visual === "-" ? lowerInterval.left : lowerInterval.right;
      pathAttrs = {
        d: ribbonPath(upperInterval.left, upperInterval.right, y1, lowerA, lowerB, y2, visual === "-"),
        class: (visual === "+" ? "link forward" : "link reverse") + (useSVColor ? " svColor" : ""),
        "opacity": CONFIG.linkOpacity,
        ...ribbonStyle
      };
      upperFillText = `upper fill: ${(upperInterval.frac * 100).toFixed(2)}%<br>`;
      lowerFillText = `lower fill: ${(lowerInterval.frac * 100).toFixed(2)}%<br>`;
    } else {
      const upperMid = (ux1 + ux2) / 2;
      const lowerMid = (lx1 + lx2) / 2;
      pathAttrs = {
        d: linkPath(upperMid, y1, lowerMid, y2, visual === "-"),
        class: (visual === "+" ? "link forward thin" : "link reverse thin") + (useSVColor ? " svColor" : ""),
        "stroke-width": strokeWidth(b.alnLen),
        "stroke-linecap": "round",
        "opacity": CONFIG.linkOpacity,
        ...thinStyle
      };
    }

    const path = makeSvgEl("path", pathAttrs);
    const marked = highlightedAlignments.has(b);
    if (useSVColor && !path.dataset.ribbonSv) path.dataset.nativeSv = svType;
    if (b.strand === "-" && !useSVColor) {
      path.dataset.reverseEvidence = "true";
    }
    if (marked) {
      path.classList.add("alignmentHighlighted");
      if (!useWideRibbon) path.setAttribute("stroke-width", Math.max(3, strokeWidth(b.alnLen) * 1.8));
    }
    path.dataset.alignmentIndex = alignmentIndex.get(b);
    path.setAttribute("role", "button");
    path.setAttribute("tabindex", "0");
    path.setAttribute("aria-pressed", String(marked));
    path.setAttribute("aria-label", `Highlight alignment ${b.upper}:${b.upperStart}–${b.upperEnd} to ${b.lower}:${b.lowerStart}–${b.lowerEnd}`);
    path.addEventListener("click", () => toggleAlignmentHighlight(b, path));
    path.addEventListener("keydown", event => {
      if (event.key !== "Enter" && event.key !== " ") return;
      event.preventDefault();
      event.stopPropagation();
      toggleAlignmentHighlight(b, path);
    });

    path.addEventListener("mousemove", (event) => {
      showTip(
        `pair: ${GENOMES[upperRow].label} → ${GENOMES[lowerRow].label}<br>` +
        `upper: ${b.upper}:${fmtInt(b.upperStart)}-${fmtInt(b.upperEnd)}<br>` +
        `lower: ${b.lower}:${fmtInt(b.lowerStart)}-${fmtInt(b.lowerEnd)}<br>` +
        `strand: ${b.strand} → displayed ${visual}<br>` +
        `length: ${fmtInt(b.alnLen)} bp<br>` +
        upperFillText +
        lowerFillText +
        (CONFIG.showSvControls===false?"":(svType==="UNCLASSIFIED" ? "No SV type decoration; native alignment only<br>" :
          `Supports: ${rawSvType}${b.assessmentStatus ? " [" + b.assessmentStatus + "]" : ""}${b.svEventIds?.length ? " (" + b.svEventIds.join(", ") + ")" : ""}${b.svDescription ? " - " + b.svDescription : ""}${b.svDisplayEvidence?.record?.evidence?.source ? " - source: " + b.svDisplayEvidence.record.evidence.source : ""}<br>`)) +
        (CONFIG.showSvControls!==false && svType!=="UNCLASSIFIED" && b.svConfidence !== undefined && b.svConfidence !== "" ? "SV confidence: " + b.svConfidence + "<br>" : "") +
        `identity: ${Number(b.identity).toFixed(4)}<br>` +
        `MAPQ: ${b.mapq ?? "unavailable"}`,
        event
      );
    });
    path.addEventListener("mouseleave", hideTip);

    svg.appendChild(path);
  }
}

function centromeresInView(layouts, rowYByOriginal) {
  const points = new Map();
  const pairs = [];
  for (const region of CEN.regions || []) {
    // Layouts and Y coordinates are keyed by original genome row, even after focus.
    const {id, row, chr, start, end} = region;
    const layout = layouts[row];
    if (id == null || !layout || !Object.prototype.hasOwnProperty.call(layout, chr)) continue;
    if (!Number.isSafeInteger(start) || !Number.isSafeInteger(end) ||
        start < 0 || end <= start || end > layout[chr].len) continue;
    const x = mapX(layout, chr, start + (end - start) / 2);
    points.set(id, {region, x, y: rowYByOriginal[row], support: []});
  }
  for (const link of CEN.links || []) {
    const source = points.get(link.source), target = points.get(link.target);
    if (!source || !target || !Number.isSafeInteger(link.blockCount) || link.blockCount <= 0) continue;
    pairs.push({source, target, count: link.blockCount});
    source.support.push({peer: target.region, count: link.blockCount});
    target.support.push({peer: source.region, count: link.blockCount});
  }
  return {points, pairs};
}

function cenLocation(r) {
  return GENOMES[r.row].label + " / " + r.chr + ": [" + fmtInt(r.start) + ", " + fmtInt(r.end) + ")";
}

function bindCenTip(el, lines) {
  const text = lines.join("\n");
  el.appendChild(makeSvgEl("title", {text}));
  el.addEventListener("mousemove", event => {
    tooltip.textContent = text;
    positionTip(event);
  });
  el.addEventListener("mouseleave", hideTip);
}

function cenLine(d) {
  const g = makeSvgEl("g", {fill: "none", "stroke-linecap": "round"});
  g.appendChild(makeSvgEl("path", {d, stroke: "white", "stroke-width": 7}));
  g.appendChild(makeSvgEl("path", {d, stroke: CEN_LINK, "stroke-width": 4, "stroke-dasharray": "10 7"}));
  return g;
}

function cenDot(x, y, radius) {
  return makeSvgEl("circle", {cx: x, cy: y, r: radius, fill: CEN_MARKER, stroke: "#292331", "stroke-width": 2.5});
}

function drawCentromereLinks(pairs) {
  for (const {source, target, count} of pairs) {
    const line = cenLine(linkPath(source.x, source.y, target.x, target.y, false));
    line.setAttribute("class", "centromere-link");
    line.setAttribute("data-source", source.region.id);
    line.setAttribute("data-target", target.region.id);
    bindCenTip(line, ["Block-supported centromere candidate pair (0-based, half-open)",
      cenLocation(source.region), cenLocation(target.region), "Supporting blocks: " + fmtInt(count)]);
    svg.appendChild(line);
  }
}

__CEN_DIALOG_JS__
function drawCentromereMarkers(points) {
  const radius = Math.max(5, Math.min(16, CONFIG.barHeight * 0.56));
  for (const {region, x, y, support} of points.values()) {
    const dot = cenDot(x, y, radius);
    dot.setAttribute("class", "centromere-marker");
    dot.setAttribute("data-region-id", region.id);
    const lines = [(CEN.label || "Candidate centromere") + ": " + (region.name || region.label || region.id),
      cenLocation(region) + " (0-based, half-open)", "Interval length: " + fmtInt(region.end - region.start) + " bp"];
    const stats = region.easycenStats || {};
    for (const key of ["Cent_Size_Mb", "Rel_Pos", "GC_Content", "CpG_Density", "Periodicity", "Size_Change_%"]) {
      const value = stats[key];
      if (Number.isFinite(value)) lines.push(key + ": " + value);
    }
    if (!CEN.positionOnly && !support.length) lines.push("No block-supported pair in this view");
    for (const {peer, count} of support) {
      lines.push("Supporting blocks: " + fmtInt(count) + " with " + cenLocation(peer));
    }
    bindCenTip(dot, lines);
    bindCentromereDetail(dot, region);
    svg.appendChild(dot);
  }
}

function drawCentromereLegend(view, top, genomes) {
  const g = makeSvgEl("g", {class: "centromere-legend", fill: cfgColor("text_color", "#111827"),
    "font-family": "Arial, sans-serif", "font-size": 28});
  const missing = new Set((CEN.stats || {}).labelsWithoutRegions || []);
  const missingHere = genomes.map(genome => genome.label).filter(label => missing.has(label));
  const notes = CEN.positionOnly ? [CEN.label, CEN.method] : ["Counts refer to candidate annotations and block-supported pairs in this view.",
    "Pair support comes from the input blocks and is independent of the SV display filters."];
  if (missingHere.length) notes.push("No matching prediction records: " + missingHere.join(", ") +
    ". This is not evidence of centromere absence.");
  bindCenTip(g, notes);
  let y = top + 26;
  g.appendChild(cenDot(28, y - 9, 10));
  g.appendChild(makeSvgEl("text", {x: 49, y, text: (CEN.label || "Centromere candidates") + ": " + fmtInt(view.points.size)}));
  if (view.pairs.length) {
    const wrap = CONFIG.width < 820;
    const x = wrap ? 14 : 430;
    if (wrap) y += 39;
    g.appendChild(cenLine("M " + x + " " + (y - 9) + " h 36"));
    g.appendChild(makeSvgEl("text", {x: x + 48, y, text: "Block-supported pairs: " + fmtInt(view.pairs.length)}));
  }
  svg.appendChild(g);
  return y + 14;
}

function parseChrList(text) {
  return String(text || "")
    .split(/[\s,;，；]+/)
    .map(x => x.trim())
    .filter(Boolean);
}

function uniqueKeepOrder(arr) {
  const seen = new Set();
  const out = [];
  for (const x of arr) {
    if (!seen.has(x)) {
      seen.add(x);
      out.push(x);
    }
  }
  return out;
}

function orderRecordsByNames(records, names) {
  const recMap = new Map(records.map(r => [r.seq_id, r]));
  const out = [];
  for (const n of names) {
    if (recMap.has(n)) out.push(recMap.get(n));
  }
  return out;
}

function hasRecord(row, chr) {
  return GENOMES[row].records.some(r => r.seq_id === chr);
}

const FOCUS_PARTNER_MIN_RATIO = 0.20;
const FOCUS_PARTNER_MAX_CHRS = 3;

function selectSupportedFocusPartners(scoreMap) {
  const ranked = Array.from(scoreMap.entries())
    .sort((a, b) => b[1] - a[1] || String(a[0]).localeCompare(String(b[0]), undefined, {numeric: true}));
  if (ranked.length === 0) return [];

  const bestScore = ranked[0][1] || 0;
  const minScore = bestScore * FOCUS_PARTNER_MIN_RATIO;
  return ranked
    .filter(([, score]) => score >= minScore)
    .slice(0, FOCUS_PARTNER_MAX_CHRS)
    .map(([chr]) => chr);
}

function resolveFocusRow(requested, chrList) {
  if (requested !== "auto") return Number(requested);

  let foundRow = null;
  const ambiguous = [];
  const missing = [];

  for (const chr of chrList) {
    const rows = [];
    for (let i = 0; i < GENOMES.length; i++) {
      if (hasRecord(i, chr)) rows.push(i);
    }
    if (rows.length === 0) missing.push(chr);
    else if (rows.length > 1) ambiguous.push(chr);
    else if (foundRow === null) foundRow = rows[0];
    else if (foundRow !== rows[0]) ambiguous.push(chr);
  }

  if (missing.length > 0) {
    alert("These chromosomes were not found:\n" + missing.join(", "));
    return null;
  }
  if (ambiguous.length > 0) {
    alert("Auto detection failed. These chromosomes exist in multiple genomes, or the input mixes chromosomes from different genomes. Please select View genome manually.\n" + ambiguous.join(", "));
    return null;
  }

  return foundRow;
}

// Cache adjacent chromosome support in native row order, independent of display flips.
let focusEdges;
function traceFocusChromosomes() {
  const rows = GENOMES.length;
  if (!focusEdges) {
    focusEdges = Array.from({length:rows}, () => ({up:new Map(), down:new Map()}));
    function addEdge(map, source, target, weight) {
      if (!map.has(source)) map.set(source, new Map());
      const scores = map.get(source);
      scores.set(target, (scores.get(target) || 0) + weight);
    }
    for (const b of BLOCKS) {
      const weight = Number(b.alnLen || 0);
      addEdge(focusEdges[b.pair].down, b.upper, b.lower, weight);
      addEdge(focusEdges[b.pair + 1].up, b.lower, b.upper, weight);
    }
  }
  const seeds = Array.from({length:rows}, () => new Set());
  for (const {row, chrs} of focus) {
    for (const chr of chrs) if (!isChrDeleted(row, chr)) seeds[row].add(chr);
  }
  const active = seeds.map(names => new Set(names));
  // Independent one-way passes prevent a branch from walking back into unrelated seed chromosomes.
  for (const step of [1, -1]) {
    const wave = seeds.map(names => new Set(names));
    for (let row = step === 1 ? 0 : rows - 1; row + step >= 0 && row + step < rows; row += step) {
      const next = row + step;
      const edges = step === 1 ? focusEdges[row].down : focusEdges[row].up;
      for (const chr of wave[row]) {
        const scores = edges.get(chr);
        if (!scores) continue;
        const visible = new Map([...scores].filter(([name]) => !isChrDeleted(next, name)));
        for (const partner of selectSupportedFocusPartners(visible)) {
          wave[next].add(partner);
          active[next].add(partner);
        }
      }
    }
  }
  return active;
}

function getCurrentData() {
  if (!focus || focus.length === 0) {
    const genomes = GENOMES.map((g, i) => ({
      label: g.label,
      records: g.records.filter(r => !isChrDeleted(i, r.seq_id)),
      rowIndex: i
    })).filter(g => g.records.length > 0);
    const blocks = BLOCKS.filter(b =>
      !isChrDeleted(b.pair, b.upper) &&
      !isChrDeleted(b.pair + 1, b.lower)
    );
    const hiddenCount = deletedChrs.size;
    return {
      genomes,
      blocks,
      note: hiddenCount ? `Hidden ${hiddenCount} chromosome(s), ${blocks.length} block(s)` : ""
    };
  }

  const active = traceFocusChromosomes();
  const genomes = GENOMES.map((g, rowIndex) => ({
    label: g.label,
    records: orderRecordsByNames(g.records, active[rowIndex]),
    rowIndex
  }));

  const blocks = BLOCKS.filter(b => {
    const upperRow = b.pair;
    const lowerRow = b.pair + 1;
    return active[upperRow] &&
      active[lowerRow] &&
      active[upperRow].has(b.upper) &&
      active[lowerRow].has(b.lower) &&
      !isChrDeleted(upperRow, b.upper) &&
      !isChrDeleted(lowerRow, b.lower);
  });

  const focusText = focus
    .map(item => `${GENOMES[item.row].label} [${item.chrs.join(", ")}]`)
    .join("; ");

  return {
    genomes,
    blocks,
    note: `Focused: ${focusText}, ${blocks.length} block(s)`
  };
}

const FEATURE_TRACKS = CONFIG.featureTracks || [];
const enabledTracks = new Set(FEATURE_TRACKS.map((_, i) => i));
const LANE_PITCH = 10;

function featureColor(track) {
  if (track.color) return track.color;
  const type = track.type.toLowerCase();
  if (type === "gene") return "#0072B2";
  if (type === "cne") return "#C54819";
  let hash = 0;
  for (const ch of type) hash = (Math.imul(31, hash) + ch.codePointAt(0)) >>> 0;
  return ["#007D62", "#9E437C", "#6252A2", "#97680C", "#087E90"][hash % 5];
}

function featureLabel(track) {
  return track.type + ": " + track.name;
}

function setupFeatureControls() {
  const wrap = document.getElementById("featureControls");
  FEATURE_TRACKS.forEach((track, i) => {
    const label = document.createElement("label");
    label.className = "check";
    const check = document.createElement("input");
    check.type = "checkbox";
    check.checked = true;
    check.addEventListener("change", () => {
      if (check.checked) enabledTracks.add(i);
      else enabledTracks.delete(i);
      draw();
    });
    const swatch = document.createElement("span");
    swatch.className = "svSwatch";
    swatch.style.background = featureColor(track);
    label.append(check, swatch, document.createTextNode(featureLabel(track)));
    wrap.appendChild(label);
  });
}

function featuresInView(genomes) {
  const chromosomes = new Map(genomes.map(g => [g.rowIndex, new Set(g.records.map(r => r.seq_id))]));
  const lanes = new Map(genomes.map(g => [g.rowIndex, []]));
  const counts = new Map();
  FEATURE_TRACKS.forEach((track, i) => {
    if (!enabledTracks.has(i)) return;
    const rows = new Map();
    for (const group of track.groups) {
      const seqs = chromosomes.get(group.row);
      if (!seqs || !seqs.has(group.chr)) continue;
      if (!rows.has(group.row)) rows.set(group.row, []);
      rows.get(group.row).push(group);
      counts.set(i, (counts.get(i) || 0) + group.items.length);
    }
    for (const [row, groups] of rows) lanes.get(row).push({track, groups});
  });
  return {lanes, counts};
}

function upperBound(values, x) {
  let lo = 0, hi = values.length;
  while (lo < hi) {
    const mid = lo + Math.floor((hi - lo) / 2);
    if (values[mid] <= x) lo = mid + 1;
    else hi = mid;
  }
  return lo;
}

// Ascending genomic offsets stay sorted on turned chromosomes. Merge only the
// painted spans; two endpoint indexes keep dense-track hover logarithmic.
function drawFeatureGroup(track, group, layout, y) {
  const {chr, row, items} = group;
  const item = layout[chr], width = item.x1 - item.x0;
  if (width <= 0 || !items.length) return;
  const scale = width / item.len, minWidth = Math.min(width, 2);
  const toX = d => item.reversed ? item.x1 - d : item.x0 + d;
  const starts = new Float64Array(items.length), ends = new Float64Array(items.length);
  const maxIndex = new Uint32Array(items.length);
  const spans = [];
  let a = 0, b = -1, longest = 0;
  const flush = () => spans.push("M" + toX(a).toFixed(3) + " " + y + "H" + toX(b).toFixed(3));
  for (let i = 0; i < items.length; i++) {
    const [start, end] = items[i];
    const left = starts[i] = Math.min(start * scale, width - minWidth);
    const right = ends[i] = Math.min(width, Math.max(end * scale, left + minWidth));
    if (right > ends[longest]) longest = i;
    maxIndex[i] = longest;
    if (left > b) {
      if (b >= 0) flush();
      a = left;
    }
    b = Math.max(b, right);
  }
  flush();
  ends.sort();
  const path = makeSvgEl("path", {class: "bed-markers", d: spans.join(""), fill: "none",
    stroke: featureColor(track), "stroke-width": 7, "pointer-events": "stroke"});
  path.addEventListener("mousemove", ev => {
    const point = svg.createSVGPoint();
    point.x = ev.clientX; point.y = ev.clientY;
    const x = point.matrixTransform(svg.getScreenCTM().inverse()).x;
    const offset = item.reversed ? item.x1 - x : x - item.x0;
    const n = upperBound(starts, offset), hits = n - upperBound(ends, offset);
    if (hits <= 0) { hideTip(); return; }
    const [start, end, name, score, strand] = items[maxIndex[n - 1]];
    const lines = [featureLabel(track), GENOMES[row].label + " / " + chr +
      ": [" + start + ", " + end + ") (" + fmtInt(end - start) + " bp)"];
    if (name !== undefined) lines.push("Name: " + name);
    if (score !== undefined) lines.push("Score: " + score);
    if (strand !== undefined) lines.push("BED strand: " + strand);
    if (hits > 1) lines.push("Showing 1 of " + fmtInt(hits) + " overlapping marks");
    tooltip.textContent = lines.join("\n");
    positionTip(ev);
  });
  path.addEventListener("mouseleave", hideTip);
  svg.appendChild(path);
}

function drawFeatureLegend(counts, top) {
  for (const [i, count] of counts) {
    const track = FEATURE_TRACKS[i];
    const y = top + 26;
    svg.appendChild(makeSvgEl("path", {d: "M14 " + (y - 7) + "h28", stroke: featureColor(track),
      "stroke-width": 7, fill: "none"}));
    const label = makeSvgEl("text", {x: 52, y, "font-size": 22,
      fill: cfgColor("text_color", "#111827"), text: featureLabel(track) + " (" + fmtInt(count) + ")"});
    svg.appendChild(label);
    if (label.getComputedTextLength() > CONFIG.width - 64) {
      label.setAttribute("textLength", Math.max(1, CONFIG.width - 64));
      label.setAttribute("lengthAdjust", "spacingAndGlyphs");
    }
    top += 36;
  }
  return top;
}

function setupSvControls() {
  const types = collectSvTypes();
  visibleSvTypes = new Set(types);
  if(CONFIG.showSvControls===false){
    document.getElementById("svColorControl").style.display="none";
    document.getElementById("svTypeControls").style.display="none";
    return;
  }

  const wrap = document.getElementById("svTypeControls");
  const modeInput = document.getElementById("svColorMode");
  const modeInfo = document.getElementById("linkColorModeInfo");
  modeInput.checked = extraInversionLinks.length > 0 || BLOCKS.some(b => svTypeOfBlock(b) !== "UNCLASSIFIED");
  wrap.innerHTML = "";

  for (const type of types) {
    const label = document.createElement("label");
    label.className = "check";

    const input = document.createElement("input");
    input.type = "checkbox";
    input.checked = true;
    input.dataset.svType = type;
    input.addEventListener("change", () => {
      if (input.checked) visibleSvTypes.add(type);
      else visibleSvTypes.delete(type);
      draw();
    });

    const text = document.createElement("span");
    text.textContent = type;
    label.append(input, text);
    wrap.appendChild(label);
    if (type !== "UNCLASSIFIED" && type !== "SYN") {
      const picker = document.createElement("input");
      picker.type = "color";
      picker.className = "svTypeColor";
      picker.value = normalizeHexColor(svColor(type)) || "#64748b";
      picker.setAttribute("aria-label", type + " link color");
      picker.addEventListener("input", () => {
        SV_COLORS[type] = picker.value;
        if (type === "INV") SV_COLORS.FRAG_INV = picker.value;
        for (const path of svg.querySelectorAll(".link[data-native-sv]")) {
          if (path.dataset.nativeSv === type || (type === "INV" && path.dataset.nativeSv === "FRAG_INV")) {
            path.style.setProperty("--sv-color", picker.value);
          }
        }
      });
      wrap.appendChild(picker);
    }
  }

  function updateColorMode() {
    svColorMode = modeInput.checked;
    modeInfo.textContent = svColorMode
      ? "Links: event colors"
      : "Links: chromosome and orientation colors";
    for (const picker of wrap.querySelectorAll(".svTypeColor")) {
      picker.hidden = !svColorMode;
    }
  }
  updateColorMode();
  modeInput.addEventListener("change", () => {
    updateColorMode();
    draw();
  });
}

function renderTraceRows(genomes, layouts) {
  return genomes.map((genome, i) => {
    const row = genome.rowIndex !== undefined ? genome.rowIndex : i;
    const chromosomes = Object.entries(layouts[row] || {})
      .sort((a, b) => a[1].x0 - b[1].x0 || naturalSort(a[0], b[0]))
      .map(([id, item]) => ({id, x0: item.x0, x1: item.x1,
        display_reversed: Boolean(item.reversed), overview_only: Boolean(item.overviewOnly)}));
    return {source_row: row, label: genome.label, chromosomes};
  });
}

function recordRenderTrace(current, layouts) {
  const trace = {schema: "autokys.render_trace.v1", coordinate_scope: "actual browser SVG x positions; native genomic coordinates unchanged",
    order_mode: document.getElementById("chromosomeOrder").value,
    canvas_width: CONFIG.width, rows: renderTraceRows(current.genomes, layouts)};
  window.AUTOKARYOSCOPE_RENDER_TRACE = trace;
  const metadata = makeSvgEl("metadata", {id: "autokys-render-trace"});
  metadata.textContent = JSON.stringify(trace);
  svg.appendChild(metadata);
}

function exportRenderTrace() {
  if (window.AUTOKARYOSCOPE_RENDER_TRACE) {
    downloadBlob(new Blob([JSON.stringify(window.AUTOKARYOSCOPE_RENDER_TRACE, null, 2)],
      {type: "application/json"}), exportFileName("layout.json"));
  }
}

function draw() {
  clearSvg();
  hideTip();

  canvasWidthInput.value = CONFIG.width;

  const current = getCurrentData();
  const features = featuresInView(current.genomes);

  drawText(CONFIG.width / 2, 34, CONFIG.title, "titleText");
  if (current.note) {
    drawText(CONFIG.width / 2, 58, current.note, "subTitle");
  }

  const plotWidth = CONFIG.width - CONFIG.marginLeft - CONFIG.marginRight;
  const hasExtraScaffolds = current.genomes.some(g => g.records.some(r => r.overviewOnly));
  const canvasWidth = CONFIG.width + (hasExtraScaffolds ? overviewExtraWidth + 2 * overviewExtraGap : 0);
  if (hasExtraScaffolds) {
    drawText(CONFIG.width + overviewExtraGap, 34, "Additional EasyCen scaffolds", "subTitle", "start");
  }
  const layouts = [];
  const rowYByOriginal = [];
  const rowYs = [], laneHeights = [];
  let extraHeight = 0;

  for (let i = 0; i < current.genomes.length; i++) {
    const originalRow = current.genomes[i].rowIndex !== undefined ? current.genomes[i].rowIndex : i;
    const y = rowYs[i] = CONFIG.rowYs[i] + extraHeight;
    laneHeights[i] = features.lanes.get(originalRow).length * LANE_PITCH;
    extraHeight += laneHeights[i];
    drawText(CONFIG.marginLeft - 18, y + 5, current.genomes[i].label, "rowLabel", "end");
    if (focus.length && !current.genomes[i].records.length) {
      drawText(CONFIG.marginLeft, y + 5, "No connected alignment in this view", "subTitle", "start");
    }
    const previousGenome = i > 0 ? current.genomes[i - 1] : null;
    const previousOriginalRow = previousGenome && previousGenome.rowIndex !== undefined ? previousGenome.rowIndex : i - 1;
    const layout = buildOverviewLayout(
      originalRow,
      previousOriginalRow,
      current.genomes[i].records,
      turned[originalRow],
      CONFIG.marginLeft,
      plotWidth,
      layouts[previousOriginalRow]
    );
    layouts[originalRow] = layout;
    rowYByOriginal[originalRow] = y;
  }

  recordRenderTrace(current, layouts);
  drawLinks(layouts, current.blocks, rowYByOriginal);
  const candidates = centromeresInView(layouts, rowYByOriginal);
  document.getElementById("centromereControls").hidden = !candidates.points.size;
  const showCandidates = candidates.points.size > 0 && cenToggle.checked;
  // Centromere candidates are shown as individually clickable markers; do not
  // draw inter-centromere connectors. Synteny ribbons remain in drawLinks().

  for (let i = 0; i < current.genomes.length; i++) {
    const originalRow = current.genomes[i].rowIndex !== undefined ? current.genomes[i].rowIndex : i;
    drawChromosomes(current.genomes[i].records, layouts[originalRow], rowYs[i], originalRow);
    features.lanes.get(originalRow).forEach(({track, groups}, lane) => {
      const y = rowYs[i] + CONFIG.barHeight / 2 + 17 + lane * LANE_PITCH;
      for (const group of groups) drawFeatureGroup(track, group, layouts[originalRow], y);
    });
  }

  let canvasHeight = CONFIG.height + extraHeight;
  if (current.genomes.length > 0) {
    const scaleGenome = current.genomes.find(g => g.records.length);
    const scaleY = CONFIG.rowYs[current.genomes.length - 1] + extraHeight + 92;
    if (scaleGenome) drawGlobalScaleBar(layouts[scaleGenome.rowIndex], scaleGenome.records, scaleY);
    if (showCandidates) {
      drawCentromereMarkers(candidates.points);
      canvasHeight = drawCentromereLegend(candidates, Math.max(canvasHeight, scaleY + 54), current.genomes);
    }
    if (features.counts.size) canvasHeight = drawFeatureLegend(features.counts, Math.max(canvasHeight, scaleY + 54));
  }
  svg.setAttribute("width", canvasWidth);
  svg.setAttribute("height", canvasHeight);
  canvasHeightInput.value = Math.round(canvasHeight);
  canvasHeightInput.min = Math.ceil(canvasHeight - flexibleRowSpace());
  svg.setAttribute("viewBox", `0 0 ${canvasWidth} ${canvasHeight}`);

  const visibleCount = current.blocks.filter(b => visibleSvTypes.has(svDisplayFamily(svTypeOfBlock(b)))).length;
  if (visibleCount === 0) {
    drawText(CONFIG.width / 2, CONFIG.height / 2, "No synteny blocks under current filters/view", "subTitle");
  }

  // Draw draggable green lines between rows
  for (let i = 0; i < current.genomes.length - 1; i++) {
    const y1 = rowYs[i] + laneHeights[i];
    const y2 = rowYs[i + 1];
    const midY = (y1 + y2) / 2;

    const g = makeSvgEl("g", {class: "vDragLine"});

    // Hit area (invisible, wider for easy grabbing)
    const hitArea = makeSvgEl("rect", {
      x: 0, y: midY - 12,
      width: CONFIG.width, height: 24,
      fill: "transparent",
      cursor: "ns-resize",
      style: "pointer-events: all;"
    });

    // Visible green line
    const line = makeSvgEl("line", {
      x1: CONFIG.marginLeft, y1: midY,
      x2: CONFIG.width - CONFIG.marginRight, y2: midY,
      stroke: "rgba(16, 185, 129, 0.4)",
      "stroke-width": 2,
      "stroke-dasharray": "8,4",
      style: "pointer-events: none;"
    });

    // Label
    const label = makeSvgEl("text", {
      x: CONFIG.marginLeft - 8, y: midY + 4,
      fill: "rgba(16, 185, 129, 0.6)",
      "font-size": "11px",
      "text-anchor": "end",
      style: "pointer-events: none;"
    });
    label.textContent = "⇕ drag";

    g.appendChild(hitArea);
    g.appendChild(line);
    g.appendChild(label);

    // Drag logic
    let startY, startYs;
    hitArea.addEventListener("mousedown", (e) => {
      e.preventDefault();
      startY = e.clientY;
      startYs = CONFIG.rowYs.slice();
      line.setAttribute("stroke", "rgba(16, 185, 129, 0.9)");
      line.setAttribute("stroke-width", "3");
      const onMove = (ev) => {
        const dy = ev.clientY - startY;
        const gap = startYs[i + 1] - startYs[i];
        const newGap = Math.max(80, gap + dy);
        const actualDy = newGap - gap;
        for (let j = i + 1; j < CONFIG.rowYs.length; j++) {
          CONFIG.rowYs[j] = startYs[j] + actualDy;
        }
        CONFIG.height = Math.max(CONFIG.height, CONFIG.rowYs[CONFIG.rowYs.length - 1] + 100);
        draw();
      };
      const onUp = () => {
        document.removeEventListener("mousemove", onMove);
        document.removeEventListener("mouseup", onUp);
        document.body.style.cursor = "";
        document.body.style.userSelect = "";
      };
      document.body.style.cursor = "ns-resize";
      document.body.style.userSelect = "none";
      document.addEventListener("mousemove", onMove);
      document.addEventListener("mouseup", onUp);
    });

    svg.appendChild(g);
  }
}


/* ====== Canvas width controls ====== */
const canvasWidthInput = document.getElementById("canvasWidthInput");
const minCanvasWidth = Math.max(600, CONFIG.marginLeft + CONFIG.marginRight + 100);
canvasWidthInput.min = minCanvasWidth;

function setCanvasWidth(width) {
  const rounded = Math.round(width);
  if (!Number.isSafeInteger(rounded)) {
    canvasWidthInput.value = CONFIG.width;
    return;
  }
  const next = Math.max(minCanvasWidth, rounded);
  if (next === CONFIG.width) {
    canvasWidthInput.value = next;
    return;
  }
  CONFIG.width = next;
  draw();
}

canvasWidthInput.addEventListener("change", () => setCanvasWidth(canvasWidthInput.valueAsNumber));
canvasWidthInput.addEventListener("keydown", event => {
  if (event.key === "Enter") {
    event.preventDefault();
    setCanvasWidth(canvasWidthInput.valueAsNumber);
  } else if (event.key === "Escape") {
    canvasWidthInput.value = CONFIG.width;
  }
});

const canvasHeightInput = document.getElementById("canvasHeightInput");
// Keep label and annotation space fixed. Only the gaps between genome rows resize.
function flexibleRowSpace() {
  return CONFIG.rowYs.slice(1).reduce((sum, y, i) =>
    sum + Math.max(0, y - CONFIG.rowYs[i] - 80), 0);
}

function setCanvasHeight(value) {
  const current = Number(svg.getAttribute("height"));
  if (!Number.isFinite(value) || value <= 0) {
    canvasHeightInput.value = Math.round(current);
    return;
  }
  const flexible = flexibleRowSpace();
  const delta = Math.max(-flexible, Math.round(value) - current);
  if (!delta) {
    canvasHeightInput.value = Math.round(current);
    return;
  }
  const ys = CONFIG.rowYs;
  let shift = 0;
  CONFIG.rowYs = ys.map((y, i) => {
    if (i) {
      const share = flexible ? Math.max(0, y - ys[i - 1] - 80) / flexible : 1 / (ys.length - 1);
      shift += delta * share;
    }
    return y + shift;
  });
  CONFIG.height += delta;
  draw();
}

canvasHeightInput.addEventListener("change", () => setCanvasHeight(canvasHeightInput.valueAsNumber));
canvasHeightInput.addEventListener("keydown", event => {
  if (event.key === "Enter") {
    event.preventDefault();
    setCanvasHeight(canvasHeightInput.valueAsNumber);
  } else if (event.key === "Escape") {
    canvasHeightInput.value = Math.round(Number(svg.getAttribute("height")));
  }
});

function resetHeight() {
  CONFIG.rowYs = ORIGINAL_ROW_YS.slice();
  CONFIG.height = ORIGINAL_HEIGHT;
  draw();
}

function resetWidth() {
  CONFIG.width = ORIGINAL_WIDTH;
  draw();
}

(function() {
  const handle = document.getElementById("resizeHandle");
  let dragging = false;
  let startX, startWidth;

  function onDown(e) {
    e.preventDefault();
    dragging = true;
    startX = e.touches ? e.touches[0].clientX : e.clientX;
    startWidth = CONFIG.width;
    handle.classList.add("active");
    document.body.style.cursor = "ew-resize";
    document.body.style.userSelect = "none";
  }

  function onMove(e) {
    if (!dragging) return;
    const clientX = e.touches ? e.touches[0].clientX : e.clientX;
    const dx = clientX - startX;
    setCanvasWidth(startWidth + dx);
  }

  function onUp() {
    if (!dragging) return;
    dragging = false;
    handle.classList.remove("active");
    document.body.style.cursor = "";
    document.body.style.userSelect = "";
  }

  handle.addEventListener("mousedown", onDown);
  document.addEventListener("mousemove", onMove);
  document.addEventListener("mouseup", onUp);
  handle.addEventListener("touchstart", onDown, {passive: false});
  document.addEventListener("touchmove", onMove, {passive: false});
  document.addEventListener("touchend", onUp);
})();

function turnChromosome() {
  const row = Number(document.getElementById("turnRow").value);
  const chr = document.getElementById("turnChr").value.trim();

  if (!chr) {
    alert("Please enter the chromosome name to turn.");
    return;
  }
  if (!hasRecord(row, chr)) {
    alert(`Not found in ${GENOMES[row].label}: ${chr}`);
    return;
  }

  if (turned[row].has(chr)) turned[row].delete(chr);
  else turned[row].add(chr);

  draw();
}

function resetTurn() {
  turned = INIT_TURNS.map(x => new Set(x));
  draw();
}

function focusChromosome() {
  const requested = document.getElementById("focusRow").value;
  const raw = document.getElementById("focusChr").value.trim();

  if (!raw) {
    alert("Please enter one or more chromosome names to view, separated by commas.");
    return;
  }

  const chrList = uniqueKeepOrder(parseChrList(raw));
  const row = resolveFocusRow(requested, chrList);
  if (row === null || row === undefined || Number.isNaN(row)) return;

  const missing = chrList.filter(chr => !hasRecord(row, chr));
  if (missing.length > 0) {
    alert(`Not found in ${GENOMES[row].label}:\n` + missing.join(", "));
    return;
  }

  const existingFocus = focus.find(item => item.row === row);
  const mergedChrList = existingFocus
    ? uniqueKeepOrder(existingFocus.chrs.concat(chrList))
    : chrList;
  if (existingFocus) {
    existingFocus.chrs = mergedChrList;
  } else {
    focus.push({row, chrs: mergedChrList});
  }
  document.getElementById("focusRow").value = String(row);
  document.getElementById("focusChr").value = mergedChrList.join(", ");
  draw();
}

function resetFocus() {
  focus = [];
  deletedChrs.clear();
  document.getElementById("focusChr").value = "";
  document.getElementById("focusRow").value = "auto";
  draw();
}

function exportPdf() {
  hideTip();
  // Browser will open the print dialog. Choose "Save as PDF".
  window.print();
}

function exportFileName(ext) {
  const safeTitle = String(CONFIG.title || "multi_synteny")
    .replace(/[\\/:*?"<>|]+/g, "_")
    .replace(/\s+/g, "_")
    .replace(/^_+|_+$/g, "") || "multi_synteny";
  return `${safeTitle}.${ext}`;
}

function cloneSvgForExport() {
  const clone = svg.cloneNode(true);
  clone.setAttribute("xmlns", "http://www.w3.org/2000/svg");

  const helpers = clone.querySelectorAll(".vDragLine");
  inlineComputedSvgStyles(svg, clone);
  helpers.forEach(el => el.remove());

  const style = document.createElementNS("http://www.w3.org/2000/svg", "style");
  style.textContent = Array.from(document.styleSheets)
    .map(sheet => {
      try {
        return Array.from(sheet.cssRules).map(rule => rule.cssText).join("\n");
      } catch (err) {
        return "";
      }
    })
    .filter(Boolean)
    .join("\n");
  clone.insertBefore(style, clone.firstChild);

  const bg = document.createElementNS("http://www.w3.org/2000/svg", "rect");
  bg.setAttribute("x", 0);
  bg.setAttribute("y", 0);
  bg.setAttribute("width", clone.getAttribute("width"));
  bg.setAttribute("height", clone.getAttribute("height"));
  bg.setAttribute("fill", "white");
  clone.insertBefore(bg, clone.firstChild);
  return clone;
}

function inlineComputedSvgStyles(sourceRoot, cloneRoot) {
  const attrProps = [
    "stroke-width", "stroke-linecap", "stroke-linejoin",
    "font-family", "font-size", "font-style", "font-weight", "text-anchor"
  ];

  function copyStyles(sourceNode, cloneNode) {
    if (sourceNode.nodeType === 1 && cloneNode.nodeType === 1) {
      const computed = window.getComputedStyle(sourceNode);

      setSvgColorAttr(cloneNode, "fill", computed.getPropertyValue("fill"), computed.getPropertyValue("fill-opacity"));
      setSvgColorAttr(cloneNode, "stroke", computed.getPropertyValue("stroke"), computed.getPropertyValue("stroke-opacity"));

      const opacity = computed.getPropertyValue("opacity");
      if (opacity && opacity !== "1") cloneNode.setAttribute("opacity", opacity);

      for (const prop of attrProps) {
        const value = computed.getPropertyValue(prop);
        if (value && value !== "auto" && value !== "normal") {
          cloneNode.setAttribute(prop, value);
        }
      }

      cloneNode.removeAttribute("class");
      cloneNode.removeAttribute("style");
    }

    const sourceChildren = sourceNode.childNodes;
    const cloneChildren = cloneNode.childNodes;
    for (let i = 0; i < sourceChildren.length; i++) {
      copyStyles(sourceChildren[i], cloneChildren[i]);
    }
  }

  copyStyles(sourceRoot, cloneRoot);
}

function setSvgColorAttr(el, attr, colorValue, opacityValue) {
  if (!colorValue) return;
  const normalized = normalizeSvgColor(colorValue);
  if (!normalized) return;

  el.setAttribute(attr, normalized.color);
  const combinedOpacity = Number(normalized.opacity) * Number(opacityValue || 1);
  if (combinedOpacity < 1) {
    el.setAttribute(`${attr}-opacity`, String(Math.max(0, Math.min(1, combinedOpacity))));
  }
}

function normalizeSvgColor(value) {
  const v = String(value).trim();
  if (!v || v === "none" || v === "transparent") return {color: "none", opacity: 1};

  const rgba = v.match(/^rgba?\(([^)]+)\)$/i);
  if (!rgba) return {color: v, opacity: 1};

  const parts = rgba[1].split(",").map(x => x.trim());
  if (parts.length < 3) return {color: v, opacity: 1};

  const rgb = parts.slice(0, 3).map(x => {
    if (x.endsWith("%")) return Math.round(parseFloat(x) * 2.55);
    return Math.round(parseFloat(x));
  }).map(x => Math.max(0, Math.min(255, x)));
  const alpha = parts.length >= 4 ? parseFloat(parts[3]) : 1;
  const hex = "#" + rgb.map(x => x.toString(16).padStart(2, "0")).join("");
  return {color: hex, opacity: Number.isFinite(alpha) ? alpha : 1};
}

function serializedSvg() {
  const clone = cloneSvgForExport();
  return '<?xml version="1.0" encoding="UTF-8"?>\n' + new XMLSerializer().serializeToString(clone);
}

function downloadBlob(blob, filename) {
  const url = URL.createObjectURL(blob);
  const a = document.createElement("a");
  a.href = url;
  a.download = filename;
  document.body.appendChild(a);
  a.click();
  a.remove();
  setTimeout(() => URL.revokeObjectURL(url), 1000);
}

function exportSvg() {
  hideTip();
  const blob = new Blob([serializedSvg()], {type: "image/svg+xml;charset=utf-8"});
  downloadBlob(blob, exportFileName("svg"));
}

function exportPng() {
  hideTip();
  const svgText = serializedSvg();
  const svgBlob = new Blob([svgText], {type: "image/svg+xml;charset=utf-8"});
  const url = URL.createObjectURL(svgBlob);
  const img = new Image();
  img.onload = function() {
    const canvas = document.createElement("canvas");
    canvas.width = img.naturalWidth;
    canvas.height = img.naturalHeight;
    const ctx = canvas.getContext("2d");
    ctx.fillStyle = "white";
    ctx.fillRect(0, 0, canvas.width, canvas.height);
    ctx.drawImage(img, 0, 0);
    canvas.toBlob(blob => {
      URL.revokeObjectURL(url);
      if (blob) downloadBlob(blob, exportFileName("png"));
    }, "image/png");
  };
  img.onerror = function() {
    URL.revokeObjectURL(url);
    alert("PNG export failed. Please try SVG export.");
  };
  img.src = url;
}

document.getElementById("turnChr").addEventListener("keydown", function(e) {
  if (e.key === "Enter") turnChromosome();
});

document.getElementById("focusChr").addEventListener("keydown", function(e) {
  if (e.key === "Enter") focusChromosome();
});

setupSvControls();
const chromosomeOrder = document.getElementById("chromosomeOrder");
chromosomeOrder.value = CONFIG.chromosomeOrder && CONFIG.chromosomeOrder !== "synteny" ? "loaded" : "synteny";
chromosomeOrder.addEventListener("change", draw);
setupFeatureControls();
draw();
</script>
__CEN_DIALOG_HTML__
</body>
</html>
"""

HTML_TEMPLATE = (HTML_TEMPLATE.replace("__CEN_DIALOG_STYLE__", centromere_popup.STYLE)
                 .replace("__CEN_DIALOG_HTML__", centromere_popup.MARKUP)
                 .replace("__CEN_DIALOG_JS__", centromere_popup.SCRIPT))
