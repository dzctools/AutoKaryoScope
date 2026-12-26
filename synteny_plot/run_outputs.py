"""Separate current products from previous runs and mapping caches."""
from contextlib import contextmanager
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import sys
import uuid
import unicodedata

from . import __version__

# Reserve only known products. Never glob prefix.* or move PAFs and caches.
_PRODUCTS = frozenset("""
run_manifest.json effective_config.json multi_synteny.html filtered_blocks.tsv all_filtered_blocks.tsv drawing_summary.tsv
chr_pair_block_counts.tsv chr_pair_dominance.tsv chromosome_correspondence.tsv
dropped_chr_pairs.tsv final_noise_filter_report.tsv dominant_chr_pair_init.tsv
auto_tune_report.tsv optimizer_selected_steps.tsv optimizer_trace.pdf optimizer_trace.plot_error.txt
partner_pruning_report.tsv dropped_partner_blocks.tsv initial_chr_block_counts.tsv
preset_selection_report.tsv asa_postprocess_trace.json asa_drawing_trace.json
output_metrics.json sv_summary.tsv sv_decisions.tsv sv_run.json sv_display_policy.json
typed_sv_run.json typed_sv_records.json typed_sv_decisions.tsv imported_sv.json
complex.html complex.links.tsv complex.audit.json centromere_regions.tsv
centromere_links.tsv centromere_summary.json multi_synteny.regions.html
multi_synteny.centromere.html multi_synteny.centromere_data external_sv
""".split())
_PAIR = re.compile(r"pair[0-9]+\.(?:existing_paf|asm5|asm10|asm20)\.(?:paf_validation|pre_asa_trace|asa_trace)\.json")


def _products(root, prefix):
    # Match the real directory entry even when the volume treats letter case
    # or Unicode normalization as insignificant. Never fold two distinct paths.
    def normalized(name):
        return unicodedata.normalize("NFD", name.casefold())

    stem = normalized(prefix + ".")
    entries = {p.name: p for p in root.iterdir()}
    found = []
    for name, path in entries.items():
        key = normalized(name)
        suffix = key[len(stem):]
        if not key.startswith(stem) or (suffix not in _PRODUCTS and not _PAIR.fullmatch(suffix)):
            continue
        expected = prefix + "." + suffix
        if expected == name:
            found.append(path)
        elif expected not in entries:
            try:
                if os.path.samestat((root / expected).lstat(), path.lstat()):
                    found.append(path)
            except FileNotFoundError:
                pass
    return sorted(found)


def _now():
    return datetime.now(timezone.utc).isoformat()


def _write(path, manifest):
    temp = path.with_name("." + manifest["run_id"] + ".tmp")
    with temp.open("x", encoding="utf-8") as out:
        json.dump(manifest, out, indent=2, default=str)
        out.write("\n")
    os.replace(temp, path)


@contextmanager
def _exclusive(lock):
    # The OS releases advisory locks even after an unhandled interruption.
    with lock.open("a+b") as stream:
        try:
            if os.name == "nt":
                import msvcrt
                stream.seek(0)
                msvcrt.locking(stream.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError as exc:
            raise RuntimeError(f"Cannot lock output prefix: {lock}") from exc
        yield


def _archive(paths, directory):
    if not paths:
        return None
    directory.mkdir(parents=True, exist_ok=False)
    for path in paths:
        path.rename(directory / path.name)
    return str(directory)


def _inputs(args):
    from .utils import split_csv
    for key in ("genomes", "positional_genomes", "sv_caller_file", "feature_bed",
                "config", "centromeres", "centromere_matrices", "region_manifest",
                "top_genome", "bottom_genome", "sv_query_hap2", "pafs", "paf",
                "pav_dir", "minimap2"):
        value = getattr(args, key, None)
        if key == "pafs" and isinstance(value, str):
            value = split_csv(value)
        for item in value if isinstance(value, (list, tuple)) else (value,):
            if not isinstance(item, (str, Path)) or not item:
                continue
            path = Path(item).expanduser()
            yield path
            # Check nested inputs as well as the manifest itself. The ordinary
            # readers remain responsible for invalid/missing input diagnostics.
            if key == "region_manifest" and path.is_file():
                try:
                    spec = json.loads(path.read_text(encoding="utf-8-sig"))
                    for group, keys in (("rows", ("fasta","window_fasta")), ("pairs", ("paf",)),
                                        ("events", ("path",)), ("tracks", ("path",))):
                        for row in spec.get(group, []):
                            for field in keys:
                                if row.get(field):
                                    yield path.parent / row[field]
                except (ValueError, TypeError, AttributeError, OSError):
                    pass
            if key == "sv_caller_file" and path.is_file() and getattr(args, "sv_caller_file_format", "auto") == "auto":
                from .sv_import import _format, _table
                try:
                    if _format(path) == "sources":
                        for _, row in _table(path, ("path",)):
                            yield path.resolve().parent / row["path"]
                except (ValueError, OSError, EOFError):
                    pass


def _protect_inputs(args, products):
    if not products:
        return
    # Compare the link location, its target and the actual filesystem identity.
    # Looking only at resolved strings misses hard links and case aliases.
    locations = {p.absolute() for p in products} | {p.resolve() for p in products}
    identities = {(s.st_dev, s.st_ino) for p in products if p.exists() for s in [p.stat()]}
    for path in _inputs(args):
        for source in (path.absolute(), path.resolve()):
            for p in (source, *source.parents):
                try:
                    s = p.stat()
                except (FileNotFoundError, NotADirectoryError):
                    s = None
                if p in locations or (s and (s.st_dev, s.st_ino) in identities):
                    raise ValueError(f"Input {source} is a previous output. Choose a different --prefix.")


@contextmanager
def current_run(root, prefix, args):
    """Publish status last. Retain diagnostics and quarantine partial products."""
    root = Path(root)
    root.mkdir(parents=True, exist_ok=True)
    with _exclusive(root / ("." + prefix + ".lock")):
        run_id = uuid.uuid4().hex
        history = root / ".autokys-history" / run_id
        path = root / (prefix + ".run_manifest.json")
        old = _products(root, prefix)
        # Never move a previous output that is itself an input.
        _protect_inputs(args, old)
        previous = _archive(old, history / "previous")
        if previous:
            print(f"[previous outputs] {previous}", file=sys.stderr)
        manifest = dict(version=__version__, run_id=run_id, status="running",
                        started_utc=_now(), argv=sys.argv, parameters=vars(args),
                        previous_outputs=previous, outputs=[])
        _write(path, manifest)
        try:
            yield manifest
        except BaseException as error:
            manifest.update(status="failed", error=f"{type(error).__name__}: {error}",
                            finished_utc=_now(), outputs=[])
            _write(path, manifest)
            partial = [p for p in _products(root, prefix) if p != path]
            manifest["failed_outputs"] = _archive(partial, history / "failed")
            if manifest["failed_outputs"]:
                target = Path(manifest["failed_outputs"])
                print(f"[failed outputs] {target}", file=sys.stderr)
                external = root / (prefix + ".external_sv")
                moved = target / external.name
                if moved.is_dir():
                    for report in moved.glob("*/runs.json"):
                        print(f"[external SV diagnostics] {report}", file=sys.stderr)
                    if isinstance(error, RuntimeError) and len(error.args) == 1 and str(external) in str(error):
                        error.args = (str(error).replace(str(external), str(moved)),)
                        manifest["error"] = f"{type(error).__name__}: {error}"
            _write(path, manifest)
            raise
        else:
            outputs = [p.name for p in _products(root, prefix) if p != path]
            manifest.update(status="complete", finished_utc=_now(), outputs=outputs)
            _write(path, manifest)
