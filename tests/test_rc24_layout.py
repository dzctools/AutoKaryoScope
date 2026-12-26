"""Run the shipped overview functions with synthetic records and a minimal SVG host."""
import shutil
import subprocess
import unittest

from synteny_plot.html_template import HTML_TEMPLATE
from synteny_plot.sv_view_assets import SV_VIEW_JS


def fragment(start, end, source=HTML_TEMPLATE):
    a = source.index(start)
    return source[a:source.index(end, a)]


HOST = r"""
const assert = require("node:assert/strict");
const CONFIG = {width:3500, gapRatio:.012, barHeight:20, curvature:.2};
const BLOCKS = [], mode = {value:"synteny"}, document = {getElementById(){return mode}};
const records = n => Array.from({length:n}, (_,i) => ({seq_id:"c"+i,length:4000000}));
const check = (layout,n,x,w) => {
  const bars=Object.values(layout).sort((a,b)=>a.x0-b.x0);
  assert.equal(bars.length,n);
  let prev=x;
  for(const bar of bars) {
    assert(bar.x0>=prev && bar.x1>bar.x0 && bar.x1<=x+w, JSON.stringify([bar,prev,x,w]));
    prev=bar.x1;
  }
};
const near=(a,b)=>assert(Math.abs(a-b)<1e-8, a+" != "+b);
""" + fragment("function buildLayout(", "function strokeWidth(")


@unittest.skipUnless(shutil.which("node"), "Node.js required for overview tests")
class OverviewLayout(unittest.TestCase):
    def run_js(self, body):
        proc = subprocess.run(["node", "-"], input=HOST + body, text=True, capture_output=True, timeout=25)
        self.assertEqual(proc.returncode, 0, proc.stderr)

    def test_default_and_zero_gap_regressions(self):
        self.run_js("""
for(const [n,ratio] of [[24,.012],[330,.012],[24,0],[330,0]]) {
  CONFIG.gapRatio=ratio;
  const r=records(n), turns=new Set(["c2"]);
  const a=buildLayout(r,turns,220,3210);
  const b=buildSyntenyLayout(1,0,r,turns,220,3210,a);
  for(const row of [a,b]) {
    check(row,n,220,3210);
    for(let i=0;i<n;++i){
      const bar=row["c"+i];
      near(bar.x0,220+3210*(i/n+i*ratio)/(1+(n-1)*ratio));
      near(bar.x1-bar.x0,3210/n/(1+(n-1)*ratio));
      assert.equal(bar.reversed,i===2);
    }
  }
  assert.equal(Boolean(layoutFits.get(b).preferred_gap_reduced),n===330||ratio===0);
}
""")

    def test_partner_sort_loaded_flip_redraw_and_additional_panel(self):
        self.run_js("""
const r=records(3), turns=new Set(["c2"]);
const original=structuredClone(r);
CONFIG.dominantChrPairKeys=[[0,"c0","c2"],[0,"c1","c1"],[0,"c2","c0"]];
for(const w of [3210,1,137.5,3210]) for(const gap of [0,.012]) {
  CONFIG.gapRatio=gap;
  const a=buildLayout(r,turns,220,w);
  for(const order of ["synteny","loaded","synteny"]) {
    mode.value=order;
    const b=buildOverviewLayout(1,0,[...r,{seq_id:"extra",length:100,overviewOnly:true}],turns,220,w,a);
    const {extra,...main}=b;
    check(main,3,220,w); check({extra},1,3555,660);
    assert.equal(main.c2.x0<main.c0.x0,order==="synteny");
    assert.equal(mapX(main,"c2",0),main.c2.x1);
    assert.equal(mapX(main,"c2",4000000),main.c2.x0);
    const c=buildOverviewLayout(2,1,r,turns,220,w,b);
    check(c,3,220,w);
  }
}
assert.deepEqual(r,original);
""")

    def test_extreme_density_unequal_lengths_and_empty(self):
        self.run_js("""
for(const n of [0,1,2,23,331,5000]) for(const w of [1,310,3210]) {
  const r=records(n);
  if(n>1) {r[0].length=4000000000; r[n-1].length=1;}
  for(const ratio of [0,.0001,.012,1,1e300]) {
    CONFIG.gapRatio=ratio;
    const a=buildLayout(r,new Set(),220,w);
    const b=buildSyntenyLayout(1,0,r,new Set(),220,w,a);
    for(const row of [a,b]) {
      check(row,n,220,w);
      if(n>1){
        const first=row.c0, last=row["c"+(n-1)];
        near(last.x1-last.x0,(first.x1-first.x0)/4000000000);
      }
    }
  }
}
""")

    def test_subpixel_svg_and_tooltip(self):
        self.run_js(fragment("function drawChromosomes(", "function drawGlobalScaleBar(") + """
const r=[{seq_id:"c",length:100}], GENOMES=[{label:"A"}];
const displayChrColor=()=>"#333", hideTip=()=>{}, fmtInt=String;
let tip="", node;
const svg={appendChild(n){node=n},createSVGPoint(){return {matrixTransform(){return this}}},
  getScreenCTM(){return {inverse(){}}}};
const showTip=s=>tip=s, makeSvgEl=(tag,attrs)=>({attrs,addEventListener(k,fn){this[k]=fn}});
for(const reversed of [false,true]){
  const l={c:{len:100,x0:220,x1:220.001,reversed}};
  drawChromosomes(r,l,21,0);
  near(node.attrs.width,.001);
  node.mousemove({clientX:220.00025,clientY:21});
  assert(tip.includes("pos: "+(reversed?75:25)+" bp"),tip);
  const {left,right}=blockIntervalX(l,"c",0,100);
  const path=ribbonPath(left,right,0,left,right,50,false);
  assert(path.includes("220.001"));
}
""")

    def test_sv_rail_at_last_base(self):
        self.run_js(fragment("function project(", "function passes(", SV_VIEW_JS)
                    + fragment("function drawMarker(", "const g = doc.createElementNS", SV_VIEW_JS)
                    + """
return d; }
const LANES={},rails=true,finite=Number.isFinite;
for(const reversed of [false,true]){
  const axis={species:"B",chr:"c",start:0,end:100,x0:3429.99,x1:3430,y:100,reversed};
  const loc={species:"B",chr:"c",start:99,end:100,geometry:"interval"};
  const s=project(loc,axis,"qry"), d=drawMarker(null,{event:{}},s);
  near(s.x0,reversed?3429.99:3429.9999);
  near(s.x1,reversed?3429.9901:3430);
  assert.equal(d,"M "+s.x0+" 124 H "+s.x1);
}
""")
