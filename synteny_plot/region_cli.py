"""Complex-region command and the connection to an ordinary AutoKyS overview."""
import argparse
import csv
import html
import json
import subprocess
from pathlib import Path
from urllib.parse import quote

from .complex_regions import build_region_data
from .region_align import align_windows


def link_overview(overview, region_name):
    """Add a sibling view without rewriting any of the overview's JS or data."""
    anchor = '<div class="toolbar">'
    if (overview.count(anchor) != 1 or "const GENOMES = " not in overview or
            "const BLOCKS = " not in overview):
        raise ValueError("Expected a standalone AutoKyS chromosome overview with its toolbar")
    href = html.escape(quote(region_name, safe=".-_"),quote=True)
    return overview.replace(anchor,anchor+'\n  <a class="region-switch" href="./'+href+
                            '">Complex region view</a> <span class="sep"></span>',1)


def export_region(manifest, output, overview_name=None, mark=False, native_blocks=()):
    from .complex_view import render_region_html
    from .complex_multiplicity import mark_multimaps
    data = build_region_data(Path(manifest))
    if native_blocks:
        from .region_sv import attach_native_support
        attach_native_support(data, native_blocks)
    if mark:
        data = mark_multimaps(data)
    page = render_region_html(data,overview_href=overview_name)
    fields = ["upper","lower","us","ue","ls","le","strand","kind","identity","mapq","tp","source",
              "source_line","paired_bp","ambiguity","ambiguity_evidence","source_file","evidence_type",
              "identity_basis","paf_us","paf_ue","paf_ls","paf_le","mapq_raw"]
    if any("nativeSvType" in link for link in data["links"]):
        fields.extend(["nativeSvType", "nativeSvIds"])
    dest = Path(output)
    audit = dest.with_suffix(".audit.json")
    table = dest.with_suffix(".links.tsv")
    if any(p.exists() for p in (dest,audit,table)):
        raise ValueError(f"Choose a new region HTML name: outputs for {dest.name} already exist")
    dest.parent.mkdir(parents=True,exist_ok=True)
    with table.open("x",encoding="utf-8",newline="") as handle:
        w=csv.writer(handle,delimiter="\t",lineterminator="\n")
        w.writerow(fields)
        for link in data["links"]:
            w.writerow([json.dumps(link[name],separators=(",",":")) if name in link and
                        isinstance(link[name],(list,dict)) else link.get(name) for name in fields])
    with audit.open("x",encoding="utf-8") as handle:
        json.dump({"title":data["title"],"rows":data["rows"],"stats":data["stats"],
                   "tracks":[{"row":t["row"],"name":t["name"],"source":t["source"],
                              "items":len(t["items"])} for t in data["tracks"]]},handle,indent=2)
        handle.write("\n")
    with dest.open("x",encoding="utf-8") as handle:
        handle.write(page)
    return data["stats"]


def main(argv=None):
    import sys
    actual = sys.argv[1:] if argv is None else argv
    if actual[:1] == ["atlas"]:
        from .complex_atlas import main as atlas_main
        return atlas_main(actual[1:])
    if actual[:1] == ["anchors"]:
        from .flank_anchors import main as anchors_main
        return anchors_main(actual[1:])
    if actual[:1] == ["anchor-align"]:
        from .flank_realign import main as align_main
        return align_main(actual[1:])
    if actual[:1] == ["anchor-view"]:
        from .flank_atlas import main as view_main
        return view_main(actual[1:])
    p=argparse.ArgumentParser(prog="AutoKaryoScope region",description=
        "Inspect adjacent, named genomic windows using raw PAF and independent annotations.")
    p.add_argument("--manifest",type=Path,required=True,help="JSON window and input manifest")
    p.add_argument("-o","--output",type=Path,required=True,help="New standalone regional .html")
    p.add_argument("--overview",type=Path,help="Make a linked copy of this existing genome/gene HTML")
    p.add_argument("--realign",action="store_true",help="Align the FASTA windows instead of reading supplied PAF")
    p.add_argument("--minimap2",default="minimap2")
    p.add_argument("--samtools",default="samtools",help="Only needed to extract windows from indexed genome FASTA")
    p.add_argument("--threads",type=int,default=2)
    p.add_argument("--preset",choices=["asm5","asm10","asm20"],default="asm20")
    p.add_argument("--secondary",action="store_true",help="Request secondary alignments (realignment only)")
    p.add_argument("--flag-multimaps",action="store_true",help="Flag multiply placed alignment intervals, not duplication calls")
    a=p.parse_args(argv)
    if a.output.suffix.lower()!=".html":
        p.error("Output must have an .html extension")
    if a.secondary and not a.realign:
        p.error("--secondary changes minimap2 output and needs --realign")
    sibling=a.output.with_suffix(".overview.html")
    try:
        source=a.manifest
        overview=None
        native_blocks = []
        reserved=[a.output,a.output.with_suffix(".links.tsv"),a.output.with_suffix(".audit.json")]
        if a.overview:
            reserved.append(sibling)
        if any(x.exists() for x in reserved):
            raise ValueError("Choose a fresh output prefix; existing outputs will not be overwritten")
        if a.overview:
            from .refresh_centromeres import load_plot
            native_blocks = load_plot(a.overview)["BLOCKS"]
            overview=link_overview(a.overview.read_text(encoding="utf-8"),a.output.name)
        if a.realign:
            source=align_windows(source,a.output.with_suffix(".alignment"),a.minimap2,a.samtools,
                                 a.threads,a.secondary,a.preset)
        stats=export_region(source,a.output,sibling.name if overview is not None else None,a.flag_multimaps,native_blocks=native_blocks)
        if overview is not None:
            with sibling.open("x",encoding="utf-8") as f:
                f.write(overview)
            print(f"Linked overview: {sibling}")
    except (OSError,ValueError,KeyError,subprocess.CalledProcessError) as exc:
        p.exit(2,f"AutoKaryoScope region: {exc}\n")
    print(f"Regional view: {a.output} ({stats['paf_drawn']} PAF rows, {stats['alignment_links']} ribbons)")


if __name__=="__main__":
    main()
