"""Load a regional alignment plot without inferring structural variants.

Coordinates returned on both axes are forward genomic, 0-based, half-open.
Alignment identity is PAF column 10 / column 11 for the original record, not
an identity estimate for a cropped segment or an all-vs-all HOR matrix.
"""

import csv
import gzip
import json
import re
from pathlib import Path

from .paf import parse_paf_fields, validate_paf_cigar
from .sv_validation import fingerprint


_CIGAR = re.compile(r"([1-9][0-9]*)([M=XIDN])")
_KINDS = {"forward", "inversion", "duplication", "inverted_duplication", "deletion"}
_EVENT_FIELDS = ("upper_chr", "upper_start", "upper_end", "lower_chr", "lower_start",
                 "lower_end", "kind", "source")
_COUNTS = ("paf_records", "paf_other_sequence", "paf_outside_window", "paf_no_cg",
           "paf_no_paired_bases", "paf_drawn", "alignment_links", "large_gap_ops",
           "event_records", "events_other_sequence", "events_outside_window", "event_links")


def _text(value, key):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{key}: expected a nonempty string")
    return value


def _integer(value, key):
    if type(value) is not int:
        raise ValueError(f"{key}: expected a JSON integer")
    return value


def _objects(doc, key):
    values = doc.get(key, [])
    if not isinstance(values, list) or not all(isinstance(v, dict) for v in values):
        raise ValueError(f"{key}: expected an array of objects")
    return values


def _open(path):
    opener = gzip.open if path.suffix.lower() == ".gz" else open
    return opener(path, "rt", encoding="utf-8-sig", newline="")


def _lines(path, *, bed=False):
    # In region and flank PAFs the first field is the query ID, even for '#'.
    with _open(path) as stream:
        for number, line in enumerate(stream, 1):
            if line.strip() and not (bed and line.startswith("#")):
                yield number, line.rstrip("\r\n").split("\t")


def _project(cigar, u0, u1, l0, l1, strand, upper, lower, split_gap):
    """Walk the two sequence axes; intersect each paired run in CIGAR offsets."""
    if strand not in ("+", "-"):
        raise ValueError("Invalid PAF strand")
    u = u0
    sign = 1 if strand == "+" else -1
    q = l0 if sign == 1 else l1
    group, segments, gaps, end = None, [], 0, 0
    for match in _CIGAR.finditer(cigar):
        if match.start() != end:
            raise ValueError("unsupported or malformed cg:Z CIGAR")
        end = match.end()
        n, op = int(match[1]), match[2]
        if op in "M=X":
            a, b = max(0, upper["start"] - u), min(n, upper["end"] - u)
            if sign == 1:
                a, b = max(a, lower["start"] - q), min(b, lower["end"] - q)
            else:
                a, b = max(a, q - lower["end"]), min(b, q - lower["start"])
            if a < b:
                ls, le = sorted((q + sign * a, q + sign * b))
                if group is None:
                    group = dict(us=u+a, ue=u+b, ls=ls, le=le, paired_bp=b-a)
                    segments.append(group)
                else:
                    group.update(ue=u+b, ls=min(group["ls"], ls), le=max(group["le"], le),
                                 paired_bp=group["paired_bp"]+b-a)
        elif n >= split_gap or op == "N":
            group = None
            gaps += 1
        if op in "M=XDN":
            u += n
        if op in "M=XI":
            q += sign*n
    if not end or end != len(cigar):
        raise ValueError("unsupported or malformed cg:Z CIGAR")
    if u != u1 or q != (l1 if sign == 1 else l0):
        raise ValueError("cg consumption disagrees with PAF target/query endpoints")
    return segments, gaps


def _paf_record(f, upper, lower, space, split_gap, counts, *, declared=None, inventory=None):
    counts["paf_records"] += 1
    row = parse_paf_fields(f, "PAF", {} if declared is None else declared)
    cigar = validate_paf_cigar(row, "PAF")
    if space == "genome" and inventory is not None:
        for axis, seq in (("t", upper), ("q", lower)):
            expected = inventory(seq, row[axis + "name"])
            if expected is not None and expected != row[axis + "len"]:
                raise ValueError(f"PAF length differs from inventory for {seq['species']}/{row[axis+'name']}")
    key = "chrom" if space == "genome" else "id"
    if (f[5], f[0]) != (upper[key], lower[key]):
        if space == "window":
            raise ValueError("window PAF target/query must match the upper/lower row ids")
        counts["paf_other_sequence"] += 1
        return []
    qlen, l0, l1 = row["qlen"], row["qstart"], row["qend"]
    ulen, u0, u1 = row["tlen"], row["tstart"], row["tend"]
    nmatch, blocklen, mapq = row["nmatch"], row["alnlen"], row["mapq"]
    strand = row["strand"]
    if space == "window":
        if any(length != row["end"]-row["start"] for length,row in ((ulen,upper),(qlen,lower))):
            raise ValueError("window PAF sequence length differs from manifest window length")
        u0, u1 = u0+upper["start"], u1+upper["start"]
        l0, l1 = l0+lower["start"], l1+lower["start"]
    elif ulen < upper["end"] or qlen < lower["end"]:
        raise ValueError("manifest window lies beyond PAF sequence length")
    if (u0 >= upper["end"] or u1 <= upper["start"] or
            l0 >= lower["end"] or l1 <= lower["start"]):
        counts["paf_outside_window"] += 1
        return []

    if cigar is None:
        counts["paf_no_cg"] += 1
        return []
    segments, gaps = _project(cigar, u0, u1, l0, l1, strand, upper, lower, split_gap)
    counts["large_gap_ops"] += gaps
    if not segments:
        counts["paf_no_paired_bases"] += 1
        return []
    counts["paf_drawn"] += 1
    counts["alignment_links"] += len(segments)
    tp = next((t[5:] for t in row["tags"] if t.startswith("tp:A:")), None)
    for s in segments:
        s.update(kind="alignment", strand=strand, identity=nmatch/blocklen if blocklen else None,
                 identity_basis="paf_record_nmatch/blocklen", nmatch=nmatch, blocklen=blocklen,
                 paf_us=u0, paf_ue=u1, paf_ls=l0, paf_le=l1,
                 mapq=None if mapq == 255 else mapq, mapq_raw=mapq, tp=tp,
                 mapping_status={"P":"primary", "S":"secondary", "I":"primary",
                                 "i":"secondary"}.get(tp, "unknown"))
    return segments


def _color(value):
    if not isinstance(value, str) or not re.fullmatch(r"#[0-9a-fA-F]{6}", value):
        raise ValueError("expected #RRGGBB color")
    return value


def _track(base, spec, row, stats):
    color = _color(spec.get("color", "#707070"))
    name = _text(spec.get("name"), "track name")
    role = spec.get("role")
    if role is not None and role not in ("primary", "auxiliary"):
        raise ValueError(f"{name}: track role must be primary or auxiliary")
    source = _text(spec.get("path"), "track path")
    path = base / source
    items = []
    for number, f in _lines(path, bed=True):
        try:
            if len(f) not in (4, 9):
                raise ValueError("expected tab-separated BED4 or BED9")
            start, end = int(f[1]), int(f[2])
            if not 0 <= start < end:
                raise ValueError("invalid BED interval")
            c = color
            details = {}
            if len(f) == 9:
                # Track-local metadata: the strand describes this feature, not a PAF link.
                details = dict(score=f[4], strand=f[5], itemRgb=f[8])
            if len(f) == 9 and f[8] not in (".", "0", ""):
                if f[8].startswith("#"):
                    c = _color(f[8])
                else:
                    rgb = list(map(int, f[8].split(",")))
                    if len(rgb) != 3 or not all(0 <= v <= 255 for v in rgb):
                        raise ValueError("invalid BED9 itemRgb")
                    c = "#%02x%02x%02x" % tuple(rgb)
            stats["bed_records"] += 1
            if f[0] != row["chrom"] or start >= row["end"] or end <= row["start"]:
                stats["bed_skipped"] += 1
                continue
            items.append(dict(start=max(start,row["start"]), end=min(end,row["end"]),
                              label=f[3], color=c, **details))
        except ValueError as exc:
            raise ValueError(f"{path}:{number}: {exc}") from exc
    stats["track_items"] += len(items)
    track = dict(row=row["id"], name=name, items=items, source=source)
    if role is not None:
        track["role"] = role
    return track


def _events(path, source, upper, lower, counts):
    with _open(path) as stream:
        reader = csv.DictReader(stream, delimiter="\t")
        names = reader.fieldnames or []
        if not set(_EVENT_FIELDS) <= set(names) or len(set(names)) != len(names):
            raise ValueError(f"{path}: invalid external event TSV header")
        for rec in reader:
            try:
                counts["event_records"] += 1
                if None in rec or any(rec[k] is None for k in _EVENT_FIELDS):
                    raise ValueError("malformed external event row")
                kind, evidence = rec["kind"], _text(rec["source"], "event evidence/source")
                if evidence.strip() == ".":
                    raise ValueError("missing external event evidence/source")
                if kind not in _KINDS:
                    raise ValueError(f"unknown external event kind: {kind!r}")
                us, ue, ls, le = (int(rec[k]) for k in ("upper_start","upper_end","lower_start","lower_end"))
                if not (0 <= us <= ue and 0 <= ls <= le):
                    raise ValueError("invalid explicit external event intervals")
                points = int(us == ue) + int(ls == le)
                if points and not (points == 1 and kind == "deletion"):
                    raise ValueError("only deletions can have a single explicit point anchor")
                if (rec["upper_chr"],rec["lower_chr"]) != (upper["chrom"],lower["chrom"]):
                    counts["events_other_sequence"] += 1
                    continue
                if not all(row["start"] <= lo < row["end"] and hi <= row["end"]
                           for lo, hi, row in ((us,ue,upper),(ls,le,lower))):
                    counts["events_outside_window"] += 1
                    continue
                counts["event_links"] += 1
                yield dict(upper=upper["id"], lower=lower["id"], us=us, ue=ue, ls=ls, le=le,
                           strand={"forward":"+", "inversion":"-", "inverted_duplication":"-"}.get(kind),
                           identity=None, mapq=None, kind=kind, source=evidence, evidence_type="external",
                           source_file=source, source_line=reader.line_num)
            except ValueError as exc:
                raise ValueError(f"{path}:{reader.line_num}: {exc}") from exc


def build_region_data(manifest_path, *, inventory=None, input_audit=None):
    """Load a JSON manifest; relative paths resolve against its parent directory.

    At least two rows are required. Each adjacent pair needs a PAF, an explicit
    event TSV, or skip:true (not_compared, no inputs, null counters).
    stats['pairs'] is in row order; paf_provided distinguishes an
    events-only pair from an observed zero (e.g. an empty PAF). Global PAF
    counters cover only pairs_with_paf. Each PAF record has exactly one terminal
    outcome: other_sequence, outside_window, no_cg, no_paired_bases or drawn.
    large_gap_ops counts CIGAR breaks (including N) on overlapping records,
    not the number of visible links or inferred events. paired_bp is the
    visible sum of M/= /X lengths; the ribbon envelope may contain smaller
    indels. No MAPQ/tp filtering. BED records have one outcome (skipped/item);
    events have one outcome (other sequence/outside window/link). Malformed
    selected records raise ValueError rather than returning partial results.
    """
    path = Path(manifest_path)
    doc = json.loads(path.read_text(encoding="utf-8-sig"))
    if not isinstance(doc, dict):
        raise ValueError("manifest must be an object")
    title = _text(doc.get("title"), "title")
    split_gap = _integer(doc.get("split_gap", 1000), "split_gap")
    if split_gap < 1:
        raise ValueError("split_gap must be positive")
    rows = []
    by_id = {}
    for spec in _objects(doc, "rows"):
        row = {k:_text(spec.get(k), k) for k in ("id","label","chrom")}
        row["species"] = _text(spec.get("species", row["label"]), "species")
        row.update({k:_integer(spec.get(k), k) for k in ("start","end")})
        if row["id"] in by_id or not 0 <= row["start"] < row["end"]:
            raise ValueError("duplicate row id or invalid window")
        rows.append(row)
        by_id[row["id"]] = row
    if len(rows) < 2:
        raise ValueError("at least two rows are required for a regional comparison")
    adjacent = {(a["id"],b["id"]): (a,b) for a,b in zip(rows,rows[1:])}
    paf_specs, skips, evt_specs = {}, {}, {key:[] for key in adjacent}
    for field in ("pairs", "events"):
        for spec in _objects(doc,field):
            key = tuple(_text(spec.get(k), k) for k in ("upper","lower"))
            if key not in adjacent:
                raise ValueError(f"{key}: expected adjacent upper/lower rows in manifest order")
            if field == "events":
                evt_specs[key].append(spec)
            elif key in paf_specs or key in skips:
                raise ValueError(f"{key}: duplicate pair declaration")
            elif type(spec.get("skip", False)) is not bool:
                raise ValueError(f"{key}: skip must be a JSON boolean")
            elif spec.get("skip", False):
                if "paf" in spec:
                    raise ValueError(f"{key}: skip:true cannot be combined with a PAF")
                skips[key] = _text(spec["reason"], "skip reason") if "reason" in spec else None
            else:
                paf_specs[key] = spec

    for key in skips:
        if evt_specs[key]:
            raise ValueError(f"{key}: skip:true cannot be combined with external events")
    missing = [f"{u} -> {v}" for u,v in adjacent
               if (u,v) not in paf_specs and (u,v) not in skips and not evt_specs[u,v]]
    if missing:
        raise ValueError("missing input for adjacent row pair(s): " + ", ".join(missing) +
                         "; provide a PAF, an explicit events TSV, or declare skip:true")

    links, tracks = [], []
    stats = dict.fromkeys(_COUNTS,0)
    stats.update(split_gap=split_gap, bed_records=0, bed_skipped=0, track_items=0, pairs=[],
                 pairs_with_paf=len(paf_specs), pairs_without_paf=len(adjacent)-len(paf_specs),
                 pairs_not_compared=len(skips), pairs_events_only=len(adjacent)-len(skips)-len(paf_specs))
    for key,(upper,lower) in adjacent.items():
        # Keep input paths and byte digests in the local audit only.
        def record_input(kind, source, space, records, links):
            if input_audit is not None:
                item = dict(upper=key[0], lower=key[1], kind=kind, path=source,
                            space=space, records=records, links=links)
                if source is not None:
                    item["sha256"] = fingerprint(path.parent / source)
                    item["status"] = "empty" if not records else "drawn" if links else "not_drawn"
                else:
                    item["status"] = "skipped"
                input_audit.append(item)

        if key in skips:
            record_input("skip", None, None, None, None)
            stats["pairs"].append(dict(upper=key[0], lower=key[1], status="not_compared",
                                       reason=skips[key], paf_provided=False, event_files_provided=0,
                                       **dict.fromkeys(_COUNTS)))
            continue
        counts = dict.fromkeys(_COUNTS,0)
        spec = paf_specs.get(key)
        if spec is not None:
            space = spec.get("space")
            if space not in ("genome","window"):
                raise ValueError(f"{key}: space must be genome or window")
            source = _text(spec.get("paf"), "paf")
            paf = path.parent / source
            declared = {}
            for number,f in _lines(paf):
                try:
                    segments = _paf_record(f,upper,lower,space,split_gap,counts,
                                           declared=declared, inventory=inventory)
                except ValueError as exc:
                    raise ValueError(f"{paf}:{number}: {exc}") from exc
                for segment in segments:
                    links.append(dict(upper=key[0],lower=key[1], source=source, source_file=source,
                                      evidence_type="paf", source_line=number,
                                      space=space, **segment))
            record_input("paf", source, space, counts["paf_records"], counts["alignment_links"])
        for event_spec in evt_specs[key]:
            source = _text(event_spec.get("path"), "event path")
            before, n = counts["event_records"], len(links)
            links.extend(_events(path.parent/source,source,upper,lower,counts))
            record_input("events", source, "genome", counts["event_records"] - before, len(links) - n)
        stats["pairs"].append(dict(upper=key[0],lower=key[1], paf_provided=spec is not None,
                                   status="compared" if spec is not None else "events_only",
                                   event_files_provided=len(evt_specs[key]), **counts))
        for name in _COUNTS:
            stats[name] += counts[name]
    for spec in _objects(doc,"tracks"):
        rid = _text(spec.get("row"), "track row")
        if rid not in by_id:
            raise ValueError(f"unknown track row: {rid}")
        tracks.append(_track(path.parent,spec,by_id[rid],stats))
    return dict(title=title, rows=rows, links=links, tracks=tracks, stats=stats)
