"""Read the six human/ape SV comparisons without running a caller or detector.

Coordinates are 0-based, half-open. Source paths are relative to data_root;
line numbers identify physical input records, including headers. Counts include
all reported sizes, not the UI's minimum-size selection. Missing/failed sources
have null counts, never a biological zero. Native classes are not adjudicated
or merged between callers.
"""

import csv
import json
import re
from collections import Counter
from pathlib import Path

from .external_sv import parse_svim, parse_syri


ASSEMBLIES = ("CHM13", "HG002_MAT", "Chimp_hap1", "Chimp_hap2")
CALLERS = ("autokys", "syri", "svim-asm")
SYRI_ROOTS = {"INV", "TRANS", "INVTR", "DUP", "INVDP", "CTX", "INVTX"}
AUTO_TYPES = {"INV", "INV_LIKE", "FRAG_INV", "INS", "DEL", "INS_DEL", "TRANS",
              "PARTNER_SWITCH", "RECIPROCAL_TRANSLOCATION_LIKE"}
MISSING = {None, "", ".", "-"}


def _source(root, path, line):
    return {"file": path.relative_to(root).as_posix(), "line": line}


def _json(path):
    with path.open(encoding="utf-8") as handle:
        return json.load(handle)


def _table(path, required):
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.reader(handle, delimiter="\t")
        fields = next(reader, [])
        if not set(required).issubset(fields) or len(fields) != len(set(fields)):
            raise ValueError(f"Missing required TSV columns: {path.name}")
        while True:
            line = reader.line_num + 1
            try:
                values = next(reader)
            except StopIteration:
                return
            if not values:
                continue
            if len(values) != len(fields):
                raise ValueError(f"Malformed TSV record: {path.name}:{line}")
            yield line, dict(zip(fields, values))


def _side(species, chrom, start, end, *, geometry="interval"):
    if chrom in MISSING or start in MISSING or end in MISSING:
        return None
    start, end = int(start), int(end)
    if start < 0 or end < start or (start == end) != (geometry == "breakpoint"):
        raise ValueError(f"Invalid {geometry}: {chrom}:{start}-{end}")
    return {"species": species, "chr": chrom, "start": start, "end": end,
            "geometry": geometry}


def _span_size(ref, qry):
    for name, side in (("ref", ref), ("qry", qry)):
        if side and side["geometry"] == "interval":
            return side["end"] - side["start"], name + "_span"
    return None, "unknown"


def _event(case, caller, native_id, native_type, kind, status, ref, qry,
           size, basis, source, evidence):
    if ref is None and qry is None:
        raise ValueError("Event has no reported coordinate side")
    if native_id in MISSING:
        native_id = "line" + str(source["line"])
    return {"id": f"{case['case']}:{caller}:{native_id}", "case": case["case"],
            "pair": case["pair"], "reference": case["reference"],
            "query": case["query"], "caller": caller, "nativeId": native_id,
            "nativeType": native_type, "type": kind, "status": status,
            "ref": ref, "qry": qry, "sizeBp": size, "sizeBasis": basis,
            "source": source, "evidence": evidence}


def _autokys(root, path, case):
    events, assessments = [], []
    required = ("sv_type", "event_id", "ref_chr", "ref_start", "ref_end",
                "qry_chr", "qry_start", "qry_end", "size", "evidence")
    for line, row in _table(path, required):
        evidence = json.loads(row["evidence"] or "{}")
        status = evidence.get("status", "CANDIDATE")
        if row["sv_type"] == "FUSION":
            assessments.append({"id": f"{case['case']}:autokys:legacy{line}",
                                "case": case["case"], "pair": case["pair"],
                                "reference": case["reference"], "query": case["query"],
                                "caller": "autokys", "nativeType": "FUSION",
                                "nativeId": row["event_id"], "status": "legacy-unvalidated",
                                "check": "legacy_fusion", "reason": "deprecated_partner_change",
                                "evidence": dict(evidence, warning="Legacy FUSION is not evidence of biological fusion",
                                                 nativeRecord=row),
                                "source": _source(root, path, line)})
            continue
        if row["sv_type"] not in AUTO_TYPES or status != "CANDIDATE":
            continue
        ref = _side(case["reference"], row["ref_chr"], row["ref_start"], row["ref_end"],
                    geometry="breakpoint" if row["ref_start"] == row["ref_end"] else "interval")
        qry = _side(case["query"], row["qry_chr"], row["qry_start"], row["qry_end"],
                    geometry="breakpoint" if row["qry_start"] == row["qry_end"] else "interval")
        size, basis = _span_size(ref, qry)
        if row["size"] not in MISSING:
            size, basis = abs(int(row["size"])), "summary.size"
        evidence = dict(evidence, direction=row.get("direction"),
                        confidence=row.get("confidence"), description=row.get("description"))
        events.append(_event(case, "autokys", row["event_id"], row["sv_type"],
                             row["sv_type"], status, ref, qry, size, basis,
                             _source(root, path, line), evidence))
    return events, assessments


def _assessments(root, path, case):
    assessments = []
    for line, row in _table(path, ("status", "check", "reason", "details_json")):
        # Anchor exclusions are quality checks, not independent SV assessments.
        if row["check"] == "anchor" or row["status"] == "CANDIDATE":
            continue
        assessments.append({"id": f"{case['case']}:autokys:assessment{line}",
                            "case": case["case"], "pair": case["pair"],
                            "reference": case["reference"], "query": case["query"],
                            "caller": "autokys", "status": row["status"],
                            "check": row["check"], "reason": row["reason"],
                            "nativeId": row.get("event_id") or None,
                            "evidence": json.loads(row["details_json"] or "{}"),
                            "source": _source(root, path, line)})
    return assessments


def _external_event(root, path, case, caller, record):
    native_type, native_id, filt, rc, rs, re, qc, qs, qe, rg, qg, size, raw = record
    original = json.loads(raw)
    kind = "DUP" if native_type.startswith("DUP:") else native_type
    ref = _side(case["reference"], rc, rs, re, geometry=rg)
    qry = _side(case["query"], qc, qs, qe, geometry=qg)
    status = "reported" if caller == "syri" else filt
    return _event(case, caller, native_id, native_type, kind, status, ref, qry,
                  None if size == "" else size, "normalized_caller_geometry",
                  _source(root, path, original["line"]), {"nativeCoordinates": original})


def _syri(root, path, case):
    events = []
    for record in parse_syri(path, include_details=True):
        kind = record[0]
        if kind in {"INS", "DEL"} or (kind in SYRI_ROOTS and json.loads(record[-1])["parent"] in MISSING):
            events.append(_external_event(root, path, case, "syri", record))
    return events


def _svim(root, path, case):
    version, version_source = None, None
    with path.open(encoding="utf-8") as handle:
        for line, raw in enumerate(handle, 1):
            if raw.startswith("##source=SVIM-asm-v"):
                version = raw.strip().split("SVIM-asm-v", 1)[1]
                version_source = _source(root, path, line)
                break
            if raw.startswith("#CHROM\t"):
                break
    events = [_external_event(root, path, case, "svim-asm", row)
              for row in parse_svim(path, include_details=True) if row[2] == "PASS"]
    return events, version, version_source


def _syri_version(root):
    path = root / "remote_results/install_check_v2.log"
    if not path.is_file():
        path = root / "install_check_v2.log"
    if not path.is_file():
        return None, None
    # This installation log records SVIM's labeled probe immediately before SyRI's.
    previous = ""
    with path.open(encoding="utf-8") as handle:
        for line, raw in enumerate(handle, 1):
            value = raw.strip()
            if previous.startswith("svim-asm ") and re.fullmatch(r"\d+\.\d+\.\d+", value):
                return value, _source(root, path, line)
            previous = value
    return None, None


def _run_status(manifest, caller, output):
    step = "svim" if caller == "svim-asm" else caller
    records = [r for r in manifest.get("history", []) if r.get("step") == step]
    if not records:
        return ("unverified" if output.exists() else "not_run"), "no_execution_record"
    code = records[-1].get("returncode")
    if code is None:
        return "unverified", "no_exit_status"
    if code != 0:
        return "failed", f"returncode={code}"
    if not output.is_file():
        return "unavailable", "successful_run_but_missing_output"
    if not output.stat().st_size:
        return "unavailable", "successful_run_but_empty_output"
    return "ok", None


def build_bundle(data_root):
    """Return a JSON-serializable, bounded evidence bundle for pairs 0..2/HSA8,17.

    The mirrored ``remote_results/runs/{case}`` directory takes precedence over
    server ``runs/{case}``; files from the two are never combined within a case.
    ``callers[*].cases[case]`` carries status, count (null unless successful),
    byType, and source metadata. ``counts.byCaller`` and ``counts.byCase`` also
    use null for incomplete results; available event totals remain separately
    visible. The bundle does not test agreement, infer absence, or apply a size
    threshold. AutoKyS candidates remain candidates, not validated variants.
    """
    root = Path(data_root).expanduser().resolve()
    events, assessments, cases = [], [], []
    callers = {name: {"id": name, "version": None, "status": "not_run", "cases": {}}
               for name in CALLERS}
    syri_version, syri_version_source = _syri_version(root)
    for pair in range(3):
        for hsa in (8, 17):
            name = f"pair{pair}_hsa{hsa}"
            directory = root / "remote_results/runs" / name
            if not directory.exists():
                directory = root / "runs" / name
            manifest_path = directory / "manifest.json"
            case = {"case": name, "pair": pair, "hsa": hsa,
                    "reference": ASSEMBLIES[pair], "query": ASSEMBLIES[pair + 1]}
            manifest, manifest_error = {}, None
            if manifest_path.is_file():
                try:
                    manifest = _json(manifest_path)
                    if not isinstance(manifest, dict) or not isinstance(manifest.get("history", []), list):
                        raise ValueError("Malformed execution manifest")
                    if any(not isinstance(record, dict) for record in manifest.get("history", [])):
                        raise ValueError("Malformed execution history")
                    for key in ("case", "pair", "reference", "query"):
                        if manifest.get(key) != case[key]:
                            raise ValueError(f"Manifest {key} disagrees with bounded case")
                    case.update({k: manifest[k] for k in ("upper_chr", "lower_chr", "scope") if k in manifest})
                except (OSError, ValueError, TypeError, AttributeError) as exc:
                    manifest_error = str(exc)
            cases.append(case)
            for caller in CALLERS:
                relative = {"autokys": "autokys/case.sv_summary.tsv", "syri": "syri/syri.out",
                            "svim-asm": "svim/variants.vcf"}[caller]
                path = directory / relative
                status, reason = _run_status(manifest, caller, path) if not manifest_error else ("failed", manifest_error)
                result = {"status": status, "reason": reason, "count": None, "byType": None,
                          "version": None, "file": path.relative_to(root).as_posix(),
                          "manifest": manifest_path.relative_to(root).as_posix()}
                caller_events, caller_assessments = [], []
                if status == "ok":
                    try:
                        if caller == "autokys":
                            run_path = directory / "autokys/case.sv_run.json"
                            run = _json(run_path) if run_path.is_file() else {}
                            result.update(version=run.get("version"), scope=run.get("scope"),
                                          thresholds=run.get("thresholds"),
                                          decisionCounts=run.get("decision_record_counts"))
                            if result["version"]:
                                result["versionSource"] = {"file": run_path.relative_to(root).as_posix(), "field": "version"}
                            if run.get("coordinate_system", "0-based half-open") != "0-based half-open":
                                raise ValueError("Unsupported AutoKyS coordinate system")
                            if any(p.get("status", "").startswith("not_assessable") for p in run.get("pair_status", [])):
                                result.update(status="not_assessable", reason="no_input_anchors")
                            else:
                                caller_events, caller_assessments = _autokys(root, path, case)
                                decisions = directory / "autokys/case.sv_decisions.tsv"
                                if decisions.is_file():
                                    caller_assessments.extend(_assessments(root, decisions, case))
                        elif caller == "syri":
                            caller_events = _syri(root, path, case)
                            result.update(version=syri_version, versionSource=syri_version_source)
                        else:
                            caller_events, version, version_source = _svim(root, path, case)
                            result.update(version=version, versionSource=version_source)
                        ids = [e["id"] for e in caller_events]
                        if len(ids) != len(set(ids)):
                            raise ValueError("Duplicate native event IDs in source")
                        if result["status"] == "ok":
                            result.update(count=len(caller_events),
                                          byType=dict(Counter(e["type"] for e in caller_events)),
                                          assessmentCount=len(caller_assessments))
                            events.extend(caller_events)
                            assessments.extend(caller_assessments)
                    except (OSError, ValueError, KeyError, TypeError, AttributeError) as exc:
                        result.update(status="failed", reason=f"ingestion_error: {exc}", count=None, byType=None)
                callers[caller]["cases"][name] = result

    by_caller, by_case, by_caller_type = {}, {}, {}
    for caller, metadata in callers.items():
        results = list(metadata["cases"].values())
        statuses = {r["status"] for r in results}
        metadata["status"] = next(iter(statuses)) if len(statuses) == 1 else "partial"
        versions = sorted({r["version"] for r in results if r["version"]})
        metadata["versions"] = versions
        metadata["version"] = versions[0] if len(versions) == 1 else None
        selected = [e for e in events if e["caller"] == caller]
        by_caller[caller] = len(selected) if statuses == {"ok"} else None
        by_caller_type[caller] = dict(Counter(e["type"] for e in selected))
        metadata["count"] = by_caller[caller]
        metadata["availableCount"] = len(selected)
    for case in cases:
        by_case[case["case"]] = {c: callers[c]["cases"][case["case"]]["count"] for c in CALLERS}
    return {"schemaVersion": 1, "assemblies": list(ASSEMBLIES), "callers": list(callers.values()),
            "coordinateSystem": "0-based half-open", "cases": cases,
            "events": events, "assessments": assessments,
            "counts": {"events": len(events), "assessments": len(assessments),
                       "scope": "available_successful_sources; all sizes; native records, not merged loci",
                       "byCaller": by_caller, "byCase": by_case,
                       "byType": dict(Counter(e["type"] for e in events)),
                       "byCallerType": by_caller_type}}
