"""Prepare three independent offline region views; optionally compose their native vectors."""

import argparse
import hashlib
import json
import os
import subprocess
import tempfile
from pathlib import Path

from .region_cli import export_region


def _sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as src:
        for chunk in iter(lambda: src.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def _save(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


def _relative(path, base):
    return os.path.relpath(path, base)


def _export_panel(source, root, letter, label, flag, seen):
    work = root / letter
    work.mkdir()
    raw = source.read_bytes()
    doc = json.loads(raw.decode("utf-8-sig"))
    if not isinstance(doc, dict):
        raise ValueError(f"{source}: expected a manifest object")
    # Region files resolve relative to region.json; plate provenance resolves relative to plate.json.
    for group, keys in (("rows", ("fasta", "window_fasta")), ("pairs", ("paf",)),
                        ("events", ("path",)), ("tracks", ("path",))):
        for item in doc.get(group, []):
            for key in keys:
                if key in item:
                    item[key] = _relative((source.parent / item[key]).resolve(), work)
    manifest = work / "region.json"
    _save(manifest, doc)
    viewer = work / "viewer.html"
    stats = export_region(manifest, viewer, mark=flag)
    # Row IDs are local to one manifest. Use the normalized assembly identity
    # from the exported audit, including the documented label fallback.
    audit = json.loads(viewer.with_suffix(".audit.json").read_text(encoding="utf-8"))
    rows = {r["id"]: (r["species"], r["chrom"], r["start"], r["end"]) for r in audit["rows"]}
    pairs = {(p["upper"], p["lower"]): p for p in doc.get("pairs", [])}
    supplied = {}
    for spec in doc.get("events", []):
        path = work / spec["path"]
        supplied.setdefault((spec["upper"], spec["lower"]), []).append(
            dict(path=_relative(path.resolve(), root), sha256=_sha256(path)))
    inputs = []
    for s in stats["pairs"]:
        u, v = key = s["upper"], s["lower"]
        if s["status"] != "not_compared":
            signature = frozenset((rows[u], rows[v]))
            if signature in seen:
                raise ValueError(f"Panel {letter} repeats a comparison of the same named windows: {u}/{v}")
            seen.add(signature)
        entry = dict(upper=u, lower=v, status=s["status"], paf_provided=s["paf_provided"],
                     paf_records=s["paf_records"] if s["paf_provided"] else None,
                     ribbons=s["alignment_links"] if s["paf_provided"] else None,
                     external_events=s["event_links"], event_sources=supplied.get(key, []))
        if s.get("reason"):
            entry["reason"] = s["reason"]
        if s["paf_provided"]:
            paf = (work / pairs[key]["paf"]).resolve()
            entry.update(paf=_relative(paf, root), sha256=_sha256(paf))
        inputs.append(entry)
    return dict(id=letter, title=label or doc["title"],
                source_manifest=_relative(source, root), source_sha256=hashlib.sha256(raw).hexdigest(),
                manifest=_relative(manifest, root), viewer=_relative(viewer, root),
                links=_relative(viewer.with_suffix(".links.tsv"), root),
                audit=_relative(viewer.with_suffix(".audit.json"), root), inputs=inputs)


def main(argv=None):
    parser = argparse.ArgumentParser(prog="AutoKaryoScope region-plate",
                                     description="Export three independent local region manifests; no realignment.",
                                     epilog="--render needs local Node, Playwright and Chromium. No automatic install.")
    parser.add_argument("--manifests", required=True, nargs=3, type=Path, metavar=("A", "B", "C"))
    parser.add_argument("-o", "--output", required=True, type=Path, help="New output directory")
    parser.add_argument("--labels", nargs=3, metavar=("TITLE_A", "TITLE_B", "TITLE_C"))
    parser.add_argument("--flag-multimaps", action="store_true", help="Flag ambiguous PAF placements in each view")
    parser.add_argument("--render", action="store_true", help="Also generate plate.svg and plate.html")
    parser.add_argument("--renderer", type=Path, default=Path(__file__).with_name("render_plate.cjs"))
    parser.add_argument("--node", default="node", help="Local Node executable")
    args = parser.parse_args(argv)
    try:
        sources = [p.resolve(strict=True) for p in args.manifests]
        if len(set(sources)) != 3:
            raise ValueError("Provide three distinct manifest files")
        if args.labels and not all(t.strip() for t in args.labels):
            raise ValueError("Panel labels cannot be blank")
        out = args.output.absolute()
        if os.path.lexists(out):
            raise ValueError(f"Choose a fresh output directory: {out} already exists")
        out = out.resolve()
        if args.render and not args.renderer.is_file():
            raise ValueError(f"Renderer not found: {args.renderer}; specify --renderer")
        out.parent.mkdir(parents=True, exist_ok=True)
        # A sibling staging directory keeps every relative path valid after publication.
        with tempfile.TemporaryDirectory(prefix=".region-plate-", dir=out.parent) as stage:
            root = Path(stage)
            seen = set()
            panels = [_export_panel(src, root, code, label, args.flag_multimaps, seen)
                      for src, code, label in zip(sources, "ABC", args.labels or [None]*3)]
            _save(root / "plate.json", dict(title="Local region comparisons", panels=panels,
                  sourceNote="Independent local windows. External labels are supplied evidence, not PAF calls."))
            if args.render:
                subprocess.run([args.node, str(args.renderer.resolve()), str(root)], check=True)
                for name in ("plate.svg", "plate.html"):
                    if not (root / name).is_file() or not (root / name).stat().st_size:
                        raise ValueError(f"Renderer did not produce {name}")
            out.mkdir()  # Never replace an existing directory, including one created concurrently.
            for child in root.iterdir():
                child.rename(out / child.name)
    except (OSError, ValueError, KeyError, TypeError, subprocess.CalledProcessError) as exc:
        parser.exit(2, f"AutoKaryoScope region-plate: {exc}\n")
    if args.render:
        print(f"Rendered plate: {out / 'plate.svg'} and {out / 'plate.html'}")
    else:
        print(f"Prepared three regional viewers and {out / 'plate.json'}. No composite figure rendered. "
              "Use --render with a fresh output directory to generate plate.svg and plate.html.")


if __name__ == "__main__":
    main()

