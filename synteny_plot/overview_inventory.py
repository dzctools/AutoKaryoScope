"""Optional append-only sequence inventory for an existing AutoKyS overview."""

import json
import re
from collections.abc import Mapping
from pathlib import Path


def extend_inventory(page, fai_paths, min_length=0):
    """Return HTML text with missing FAI records appended to each GENOMES row.

    Pass HTML text and FAI paths in original species order. A sequence of paths
    uses the exact filename <label>.fa.fai; an ordered label:path mapping may
    use arbitrary filenames. The length threshold applies only to additions.
    The function reads indexes but never opens or writes an output page.
    """
    if not isinstance(page, str) or type(min_length) is not int or min_length < 0:
        raise ValueError("expected HTML text and a nonnegative integer min_length")
    matches = list(re.finditer(r"(?m)^[ \t]*const[ \t]+GENOMES\s*=\s*", page))
    if len(matches) != 1:
        raise ValueError("expected exactly one const GENOMES JSON declaration")
    start = matches[0].end()
    genomes, consumed = json.JSONDecoder().raw_decode(page[start:])
    end = start + consumed
    if not re.match(r"\s*;", page[end:end+256]) or not isinstance(genomes, list) or not genomes:
        raise ValueError("invalid GENOMES declaration")
    labels = [g["label"] for g in genomes]
    if any(not isinstance(s, str) or not s for s in labels) or len(set(labels)) != len(labels):
        raise ValueError("missing or duplicate species label")
    if isinstance(fai_paths, Mapping):
        if list(fai_paths) != labels:
            raise ValueError("FAI mapping labels/order must match GENOMES")
        paths = [Path(fai_paths[label]) for label in labels]
    else:
        paths = [Path(p) for p in fai_paths]
        if [p.name for p in paths] != [s + ".fa.fai" for s in labels]:
            raise ValueError("expected one <label>.fa.fai per species, in GENOMES order")
    if len(set(p.resolve() for p in paths)) != len(paths):
        raise ValueError("same FAI supplied for multiple species")
    changed = False
    for genome, path in zip(genomes, paths):
        records = genome["records"]
        if not isinstance(records, list):
            raise ValueError("expected a GENOMES records array")
        indexed = {}
        with path.open(encoding="utf-8") as handle:
            for lineno, line in enumerate(handle, 1):
                f = line.rstrip("\r\n").split("\t")
                if (len(f) < 5 or not f[0] or any(c.isspace() for c in f[0])
                        or not re.fullmatch(r"[0-9]+", f[1]) or int(f[1]) < 1
                        or f[0] in indexed):
                    raise ValueError(f"{path}:{lineno}: invalid or duplicate FAI record")
                indexed[f[0]] = int(f[1])
        if not indexed:
            raise ValueError(f"{path}: empty FAI")
        present = set()
        for r in records:
            name = r["seq_id"]
            if (name in present or type(r.get("length")) is not int
                    or indexed.get(name) != r["length"]):
                raise ValueError(f"{path}: duplicate, absent or length-mismatched original {name!r}")
            present.add(name)
        # Original order values can be sparse (e.g. 325 for one displayed scaffold).
        order = 1 + max((r.get("order", i) for i,r in enumerate(records)), default=-1)
        for name, length in indexed.items():
            if name not in present and length >= min_length:
                records.append({"seq_id": name, "length": length, "order": order})
                order += 1
                changed = True
    if not changed:
        return page
    data = json.dumps(genomes, ensure_ascii=True, separators=(",", ":"))
    data = data.replace("<", "\\u003c").replace(">", "\\u003e").replace("&", "\\u0026")
    return page[:start] + data + page[end:]
