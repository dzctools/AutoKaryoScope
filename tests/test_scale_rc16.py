"""Exercise the actual scale-bar function with a minimal SVG host."""
import shutil
import subprocess
import unittest

from synteny_plot.html_template import HTML_TEMPLATE


class ScaleBar(unittest.TestCase):
    @unittest.skipUnless(shutil.which("node"), "Node.js needed for JS runtime assertions")
    def test_scale_uses_native_bp_and_fits_focused_chromosomes(self):
        source = HTML_TEMPLATE
        fmt = source[source.index("function fmtBp("):source.index("function fmtInt(")]
        draw = source[source.index("function drawGlobalScaleBar("):source.index("function drawLinks(")]
        host = """
const assert=require('assert');
const CONFIG={width:3500,marginLeft:220,marginRight:70};
const nodes=[];
const svg={appendChild(node){nodes.push(node)}};
const makeSvgEl=(tag,attrs)=>({tag,attrs,getBBox(){return {x:this.attrs.x,width:70}},
    setAttribute(k,v){this.attrs[k]=v}});
for(const [length, bp, label] of [[200000000,50000000,"50 Mb"],[20000000,10000000,"10 Mb"],
    [5000000,2000000,"2 Mb"],[130000,50000,"50 kb"],[690,200,"200 bp"]]){
    nodes.length=0;
    drawGlobalScaleBar({c:{x0:220,x1:3430}},[{seq_id:'c',length}],502);
    const bar=nodes[0].attrs;
    assert(bar.x1>=220 && bar.x2<=3430 && bar.x1<bar.x2);
    assert(Math.abs((bar.x2-bar.x1)*length/3210-bp)<1e-6);
    assert.equal(nodes.at(-1).textContent,label);
}
"""
        result = subprocess.run(["node", "-e", fmt+draw+host], capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
