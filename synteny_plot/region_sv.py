"""Transfer verified native SV support onto segments of the same genomic PAF record."""
from .display_policy import project_block


def attach_native_support(data, blocks):
    rows = {r["id"]: r for r in data["rows"]}
    support = {}
    for block in blocks:
        if block.get("displayStatus") != "sv":
            continue
        b = project_block(block)
        if b["displayStatus"] != "sv":
            continue
        key = tuple(b.get(k) for k in ("upperGenome", "upper", "upperStart", "upperEnd",
                    "lowerGenome", "lower", "lowerStart", "lowerEnd", "strand", "pafLine",
                    "mapq", "pafType"))
        support[key] = b
    for seg in data["links"]:
        if seg.get("kind") != "alignment" or seg.get("space") != "genome":
            continue
        u, l = rows[seg["upper"]], rows[seg["lower"]]
        key = (u["label"], u["chrom"], seg["paf_us"], seg["paf_ue"],
               l["label"], l["chrom"], seg["paf_ls"], seg["paf_le"],
               seg["strand"], seg["source_line"], seg["mapq_raw"], seg.get("tp"))
        if key in support:
            b = support[key]
            seg.update(nativeSvType=b["svType"], nativeSvIds=b["svEventIds"])
