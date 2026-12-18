"""Separate current products from previous runs and mapping caches."""
from contextlib import contextmanager
from datetime import datetime, timezone
import json
import os
from pathlib import Path
import re
import sys
import uuid

from . import __version__

# Reserve only known products. Never glob prefix.* or move PAFs and caches.
_PRODUCTS = frozenset("""
run_manifest.json effective_config.json multi_synteny.html filtered_blocks.tsv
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
    stem = prefix + "."
    return sorted(p for p in root.iterdir() if p.name.startswith(stem)
                  and (p.name[len(stem):] in _PRODUCTS or _PAIR.fullmatch(p.name[len(stem):])))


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
        for key in ("genomes", "positional_genomes", "sv_caller_file", "feature_bed",
                    "config", "centromeres", "centromere_matrices", "region_manifest",
                    "top_genome", "bottom_genome", "sv_query_hap2", "pafs", "paf"):
            value = getattr(args, key, None)
            for item in value if isinstance(value, (list, tuple)) else (value,):
                if isinstance(item, str) and item:
                    source = Path(item).expanduser().resolve()
                    if any(p == source or p in source.parents for p in old):
                        raise ValueError(f"Input {source} is a previous output. Choose a different --prefix.")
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
            _write(path, manifest)
            raise
        else:
            outputs = [p.name for p in _products(root, prefix) if p != path]
            manifest.update(status="complete", finished_utc=_now(), outputs=outputs)
            _write(path, manifest)
