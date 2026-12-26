"""Refresh an existing centromere bundle without changing Overview or Complex."""

import argparse
import base64
from collections import Counter
import csv
import gzip
import json
from pathlib import Path
import shutil

from .annotation_bundle import _dump
from .centromere_detail_view import render_detail
from .centromere_ordered import summarize_comparison
from .centromere_similarity import _sha
from .matrix_provenance import validate_matrix_provenance


def refresh_atlas(bundle, output, matrix_files=()):
    bundle, output = Path(bundle).resolve(), Path(output).resolve()
    if output.exists() or output.is_relative_to(bundle):
        raise ValueError("Output must be a new directory outside the source bundle")
    data = json.loads((bundle / "centromere_details.json").read_text(encoding="utf-8"))
    for comparison in data["comparisons"]:
        comparison["orderedSummary"] = summarize_comparison(comparison)
    additions = []
    for path in matrix_files:
        matrices = json.loads(Path(path).read_text(encoding="utf-8"))
        if not isinstance(matrices, list) or any("cells" not in m or m.get("dataFile") for m in matrices):
            raise ValueError("Expected a matrix list with inline cells in each input")
        additions.extend(matrices)
    candidates = {c["id"]: c for c in data["candidates"]}
    for m in additions:
        if m.get("parameters", {}).get("identityUnits") == "percent":
            for cell in m["cells"]:
                if cell.get("identity") is not None:
                    cell["identity"] /= 100
            m["parameters"] = dict(m["parameters"], identityUnits="fraction", inputIdentityUnits="percent")
        elif m.get("parameters", {}).get("identityUnits") != "fraction":
            raise ValueError(f"Matrix needs explicit percent or fraction units: {m.get('id')}")
    data["matrices"].extend(additions)
    for matrix in data["matrices"]:
        validate_matrix_provenance(matrix, candidates)
    render_detail(data)
    # render_detail validates the local path syntax, but the published bundle
    # also needs every existing payload, including those from an earlier refresh.
    for group, field in (("candidates", "detailFile"), ("matrices", "dataFile")):
        for record in data[group]:
            if record.get(field) is None:
                continue
            path = bundle / record[field]
            if not path.is_file() or not path.stat().st_size:
                raise ValueError(f"Missing or empty {field} for {record['id']}: {record[field]}")
    shards = {}
    n = 0
    for matrix in additions:
        while True:
            n += 1
            dest = f"centromere_data/atlas_m{n:04d}.js"
            if not (bundle / dest).exists():
                break
        matrix["dataFile"] = dest
        arrays = _dump({"cells": matrix.pop("cells")}).encode("utf-8")
        packed = dict(encoding="gzip-base64", payload=base64.b64encode(gzip.compress(arrays, mtime=0)).decode("ascii"))
        shards[dest] = ("window.AutoKySMatrixData=window.AutoKySMatrixData||{};\n"
                        f'window.AutoKySMatrixData[{_dump(matrix["id"])}]={_dump(packed)};\n')
    html = render_detail(data)
    shutil.copytree(bundle, output, ignore=shutil.ignore_patterns(".DS_Store", "release_manifest.json"))
    (output / "centromere_data").mkdir(exist_ok=True)
    for path, contents in shards.items():
        (output / path).write_text(contents, encoding="utf-8")
    (output / "centromere_details.json").write_text(_dump(data), encoding="utf-8")
    (output / "centromere.html").write_text(html, encoding="utf-8")
    with (output / "centromere_ordered.tsv").open("w", encoding="utf-8", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow(("comparison_id", "upper_id", "lower_id", "status", "input_links", "distinct_envelopes",
                         "upper_window_bp", "lower_window_bp", "upper_union_span_bp", "lower_union_span_bp",
                         "selected_strand", "forward_score", "reverse_score", "upper_path_span_bp",
                         "lower_path_span_bp", "path_link_indexes_0_based", "ambiguity_reasons", "coordinate_basis"))
        for c in data["comparisons"]:
            s = c["orderedSummary"]
            selected = s["status"] == "unique"
            writer.writerow((c["id"], c["upperId"], c["lowerId"], s["status"], s["linkCounts"]["input"],
                             s["linkCounts"]["unique"], *s["windowBp"], *s["allCoverageBp"],
                             s["orientation"] if selected else None, s["orientationScores"]["+"],
                             s["orientationScores"]["-"], *(s["pathCoverageBp"] if selected else [None, None]),
                             ",".join(map(str, s["pathIndices"])) if selected else "",
                             ",".join(s["ambiguityReasons"]), s["coordinateBasis"]))
    files = {str(p.relative_to(output)): _sha(p) for p in sorted(output.rglob("*")) if p.is_file()}
    for name in (data.get("overviewHref"), data.get("complexHref")):
        if name and files[name] != _sha(bundle / name):
            raise AssertionError(f"Source layout changed: {name}")
    (output / "release_manifest.json").write_text(json.dumps(files, indent=2) + "\n", encoding="utf-8")
    return dict(candidates=len(candidates), matrices=len(data["matrices"]),
                comparisons=dict(Counter(c["orderedSummary"]["status"] for c in data["comparisons"])))


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("bundle", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--matrices", action="append", type=Path, default=[])
    args = parser.parse_args(argv)
    try:
        summary = refresh_atlas(args.bundle, args.output, args.matrices)
    except (ValueError, OSError) as exc:
        parser.exit(1, f"Centromere atlas failed: {exc}\n")
    print(json.dumps(summary))


if __name__ == "__main__":
    main()
