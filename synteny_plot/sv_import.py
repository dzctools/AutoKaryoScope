"""Import completed SV calls into the ordinary native-coordinate viewer."""

import csv
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path

from .external_sv import parse_syri, parse_svim, _breakend
from .utils import open_maybe_gzip

MISSING = {None, "", ".", "-"}
VCF_CALLERS = ("sniffles", "cutesv", "pbsv", "manta", "delly", "svim",
               "paftools", "svanalyzer", "dipcall", "pav", "gsalign")
ASSEMBLY_FORMATS = {"assemblytics-bed": "assemblytics", "mumandco-vcf": "mumandco",
                    "nucdiff-gff": "nucdiff", "svmu-tsv": "svmu", "smartie-sv-bed": "smartie-sv"}
FORMATS = ("auto", "tsv", "syri-out", "svim-asm-vcf", "vcf", "autokys-summary",
           *(name + "-vcf" for name in VCF_CALLERS), *ASSEMBLY_FORMATS)
REQUIRED = ("reference", "query", "caller", "native_type", "id",
            "ref_chr", "ref_start", "ref_end", "query_chr", "query_start", "query_end")


def _configure_csv_field_limit():
    """Allow evidence-bearing TSV cells larger than csv's 128 KiB default.

    External caller tables may carry full native-coordinate JSON or long
    sequence/support evidence.  Raise the parser limit without imposing a
    truncation policy, while retaining the documented platform-safe fallback
    for runtimes where ``sys.maxsize`` cannot fit the C integer argument.
    """
    target = sys.maxsize
    while target > 0:
        try:
            csv.field_size_limit(target)
            return target
        except OverflowError:
            target //= 10
    raise RuntimeError("Unable to configure a safe CSV field-size limit")


CSV_FIELD_LIMIT = _configure_csv_field_limit()


def add_import_options(parser):
    parser.add_argument("--sv-caller-file", action="append", default=[],
                        metavar="FILE",
                        help="Plot completed SV results. Repeat for multiple files. Accepts SyRI .out, "
                             "SVIM-asm VCF, standard SV VCF (Sniffles, cuteSV, pbsv, Manta, Delly, SVIM), "
                             "assembly caller BED/GFF/TSV, custom event TSV or a multi-pair source TSV. See examples/sv-import and "
                             "docs/sv-caller-file.md. Calls are imported without running their callers.")
    parser.add_argument("--sv-caller-file-format", choices=FORMATS, default="auto",
                        help="Format for directly supplied SV files. Default: auto. "
                             "A source TSV can specify a different format for each file.")


def _table(path, required=()):
    with open_maybe_gzip(path, "rt") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        fields = reader.fieldnames or []
        if not fields or len(fields) != len(set(fields)) or not set(required).issubset(fields):
            raise ValueError(f"{path}: missing required columns or duplicate TSV header")
        for row in reader:
            if None in row or any(v is None for v in row.values()):
                raise ValueError(f"{path}:{reader.line_num}: expected {len(fields)} TSV fields")
            yield reader.line_num, row


def _format(path):
    with open_maybe_gzip(path, "rt") as handle:
        first = None
        vcf = False
        for line in handle:
            if re.match(r"##source=.*MUMandCo", line, re.I):
                return "mumandco-vcf"
            if line.startswith("#reference\tref_start\t"):
                return "assemblytics-bed"
            if line.startswith("#target_name\ttarget_start_0\t"):
                return "smartie-sv-bed"
            if line.startswith("##fileformat=VCF"):
                vcf = True
            if re.match(r"##source=.*SVIM-asm", line, re.I):
                return "svim-asm-vcf"
            if line.startswith("#CHROM\t"):
                return "vcf"
            if not line.strip() or line.startswith("#"):
                continue
            first = line.rstrip("\r\n").split("\t")
            break
    if vcf:
        return "vcf"
    fields = set(first or [])
    if {"REF_CHROM", "REF_START", "REF_END", "SV_TYPE"} <= fields:
        return "svmu-tsv"
    if first and len(first) == 9 and first[1].startswith("NucDiff"):
        return "nucdiff-gff"
    if {"reference", "query", "format", "path"} <= fields:
        return "sources"
    if set(REQUIRED) <= fields:
        return "tsv"
    if {"sv_type", "event_id", "ref_start", "qry_start"} <= fields:
        return "autokys-summary"
    if first and len(first) >= 11 and first[10] in {
            "SYN", "SYNAL", "INV", "INVAL", "TRANS", "TRANSAL", "INVTR", "INVTRAL",
            "DUP", "DUPAL", "INVDP", "INVDPAL", "INS", "DEL", "NOTAL", "SNP", "HDR",
            "CTX", "INVTX", "TDM", "CPL"}:
        return "syri-out"
    raise ValueError(f"{path}: unrecognized SV format; use --sv-caller-file-format or a source TSV")


def _assembly_native(path, fmt):
    from .assembly_callers import _bed, _mumandco, _nucdiff, _svmu
    caller = ASSEMBLY_FORMATS[fmt]
    events = (_mumandco(path) if caller == "mumandco" else _nucdiff([path]) if caller == "nucdiff"
              else _svmu(path) if caller == "svmu" else _bed(path, caller))
    for index, event in enumerate(events, 1):
        kind, ident, filt, rc, rs, re_, qc, qs, qe, rg, qg, size, raw = event
        yield index, dict(caller=caller, native_type=kind, id=ident, filter=filt,
                         ref_chr=rc, ref_start=rs, ref_end=re_, query_chr=qc, query_start=qs, query_end=qe,
                         ref_geometry=rg, query_geometry=qg, size_bp=size, native_coordinates_json=raw)


def _native(path, fmt):
    # Existing caller parsers implement their own event-specific coordinate conventions.
    parser = parse_syri if fmt == "syri-out" else parse_svim
    if str(path).endswith(".gz"):
        import tempfile
        with tempfile.TemporaryDirectory() as scratch:
            plain = Path(scratch) / "calls"
            with open_maybe_gzip(path, "rt") as source:
                plain.write_text(source.read())
            records = list(parser(plain, include_details=True))
    else:
        records = parser(path, include_details=True)
    for record in records:
        kind, ident, filt, rc, rs, re_, qc, qs, qe, rg, qg, size, raw = record
        original = json.loads(raw)
        if fmt == "syri-out" and kind not in {"INS", "DEL"} and original.get("parent") not in MISSING:
            continue
        yield original["line"], dict(caller="syri" if fmt == "syri-out" else "svim-asm",
            native_type=kind, id=ident, filter=filt, ref_chr=rc, ref_start=rs, ref_end=re_,
            query_chr=qc, query_start=qs, query_end=qe, ref_geometry=rg,
            query_geometry=qg, size_bp=size, native_coordinates_json=raw)


def _vcf(path, caller=None):
    """Decode VCF padding and ALT alleles; retain sample fields without interpreting GT."""
    header = None
    with open_maybe_gzip(path, "rt") as handle:
        for lineno, text in enumerate(handle, 1):
            if text.startswith("##"):
                if caller is None and text.lower().startswith("##source="):
                    source = text.lower()
                    caller = next((c for c in VCF_CALLERS if c in source), None)
                continue
            if text.startswith("#CHROM\t"):
                header = text.rstrip("\r\n").split("\t")
                if header[:8] != ["#CHROM", "POS", "ID", "REF", "ALT", "QUAL", "FILTER", "INFO"]:
                    raise ValueError(f"{path}:{lineno}: invalid VCF header")
                continue
            if not text.strip():
                continue
            try:
                if header is None:
                    raise ValueError("missing #CHROM VCF header")
                row = text.rstrip("\r\n").split("\t")
                if len(row) != len(header):
                    raise ValueError("VCF field count disagrees with header")
                chrom, position, ident, ref, alternatives, quality, filt, info = row[:8]
                pos = int(position)
                if pos < 1:
                    raise ValueError("VCF POS must be positive")
                tags = dict(x.split("=", 1) if "=" in x else (x, True)
                            for x in info.split(";") if x != ".")
                alts = alternatives.split(",")
                for ai, alt in enumerate(alts):
                    if alt in {".", "*", "<NON_REF>"}:
                        continue
                    def value(key):
                        values = str(tags.get(key, ".")).split(",")
                        if len(values) not in (1, len(alts)):
                            raise ValueError(f"{key} must have one value or one per ALT allele")
                        return values[ai] if len(values) > 1 else values[0]
                    def integer(key):
                        v = value(key)
                        return None if v == "." else int(v)
                    symbolic = alt.startswith("<") and alt.endswith(">")
                    kind = value("SVTYPE")
                    if kind == ".":
                        kind = alt[1:-1] if symbolic else "BND" if "[" in alt or "]" in alt else ""
                    base = kind.split(":")[0].upper()
                    native = dict(line=lineno, coordinate_system="VCF", record=dict(zip(header, row)),
                                  allele_index=ai + 1, alt=alt)
                    end, svlen = integer("END"), integer("SVLEN")
                    size = abs(svlen) if svlen is not None else None
                    if base in {"BND", "TRA"}:
                        if base == "BND":
                            start, extra = _breakend(pos, alt)
                            native.update(extra)
                        else:
                            start = pos
                            if tags.get("CHR2") and end is not None:
                                native["remote_reference"] = dict(chromosome=tags["CHR2"], pos_1based=end)
                        stop = start
                        size = None
                    elif symbolic:
                        start = pos  # VCF symbolic alleles use the preceding padding base at POS.
                        if base == "INS":
                            stop = start
                        else:
                            stop = end if end is not None else start + abs(svlen) if svlen is not None else None
                            if stop is None or stop <= start:
                                raise ValueError("symbolic SV requires END > POS or a nonzero SVLEN")
                            if size is None:
                                size = stop - start
                    else:
                        if not re.fullmatch("[ACGTNacgtn]+", ref) or not re.fullmatch("[ACGTNacgtn]+", alt):
                            raise ValueError("unsupported explicit VCF allele")
                        a, b, start = ref.upper(), alt.upper(), pos - 1
                        while a and b and a[0] == b[0]:
                            a, b, start = a[1:], b[1:], start + 1
                        while a and b and a[-1] == b[-1]:
                            a, b = a[:-1], b[:-1]
                        if not kind and len(a) != len(b):
                            kind = "INS" if not a else "DEL" if not b else ""
                        if not kind:  # SNPs and ordinary substitutions have no SV class.
                            continue
                        stop = start + len(a)
                        if size is None:
                            size = len(b) if base == "INS" or kind == "INS" else len(a)
                    yield lineno, dict(caller=caller or "vcf", native_type=kind, id=ident,
                        filter=filt, ref_chr=chrom, ref_start=start, ref_end=stop,
                        query_chr=".", query_start=".", query_end=".",
                        size_bp=size if size is not None else ".", native_coordinates_json=json.dumps(native))
            except (ValueError, KeyError, IndexError) as exc:
                raise ValueError(f"{path}:{lineno}: {exc}") from exc
    if header is None:
        raise ValueError(f"{path}: missing #CHROM VCF header")


def _summary(path, pair):
    for line, row in _table(path):
        if row.get("pair", str(pair)) != str(pair):
            continue
        evidence = json.loads(row.get("evidence") or "{}")
        if evidence.get("status", "CANDIDATE") not in {"CANDIDATE", "TYPE_SUPPORTED"} or row["sv_type"] == "FUSION":
            continue
        yield line, dict(caller="autokys", native_type=row["sv_type"], id=row["event_id"],
            ref_chr=row["ref_chr"], ref_start=row["ref_start"], ref_end=row["ref_end"],
            query_chr=row["qry_chr"], query_start=row["qry_start"], query_end=row["qry_end"],
            size_bp=row.get("size"), filter="CANDIDATE", native_coordinates_json=json.dumps(evidence))


def load_files(paths, labels, records, fmt="auto"):
    """Validate all imported coordinates against the original assembly inventories."""
    from .sv_visualization import validate_bundle
    lengths = {label: {r["seq_id"]: r["length"] for r in inventory}
               for label, inventory in zip(labels, records)}
    if len(set(labels)) != len(labels):
        raise ValueError("SV import needs unique assembly labels")
    pairs = {(labels[i], labels[i+1]): i for i in range(len(labels)-1)}
    events, sources = [], []
    def read(path, selected_format, comparison=None, caller=None):
        path = Path(path).expanduser().resolve()
        format_ = _format(path) if selected_format == "auto" else selected_format
        if format_ == "sources":
            for line, row in _table(path, ("reference", "query", "format", "path")):
                if row["format"] not in FORMATS:
                    raise ValueError(f"{path}:{line}: unknown format {row['format']}")
                child = (path.parent / row["path"]).resolve()
                if child == path or _format(child) == "sources":
                    raise ValueError(f"{path}:{line}: nested source tables are unsupported")
                read(child, row["format"], (row["reference"], row["query"]), row.get("caller") or None)
            return
        if format_ != "tsv" and comparison is None:
            if len(labels) != 2:
                raise ValueError(f"{path}: raw SV files for multiple pairs need a source TSV with reference/query labels")
            comparison = (labels[0], labels[1])
        if comparison is not None and comparison not in pairs:
            raise ValueError(f"{path}: reference/query must name an adjacent pair in --genomes order")
        pair = pairs.get(comparison, 0)
        if format_ == "tsv":
            rows = _table(path, REQUIRED)
        elif format_ == "autokys-summary":
            rows = _summary(path, pair)
        elif format_ in {"syri-out", "svim-asm-vcf"}:
            rows = _native(path, format_)
        elif format_ in ASSEMBLY_FORMATS:
            rows = _assembly_native(path, format_)
        elif format_ == "vcf" or format_.endswith("-vcf"):
            rows = _vcf(path, caller or (format_[:-4] if format_ != "vcf" else None))
        else:
            raise ValueError(f"{path}: unsupported SV format {format_}")
        source_index = len(sources)
        source = dict(file=str(path), format=format_, reference=comparison[0] if comparison else None,
                      query=comparison[1] if comparison else None, count=0)
        sources.append(source)
        for line, row in rows:
            try:
                ref, qry = row.get("reference"), row.get("query")
                comp = (ref, qry) if format_ == "tsv" else comparison
                if comp not in pairs or (comparison is not None and comp != comparison):
                    raise ValueError("reference/query must match the declared adjacent comparison")
                pair = pairs[comp]
                if row.get("pair") not in MISSING and int(row["pair"]) != pair:
                    raise ValueError("pair index disagrees with reference/query")
                sides = {}
                for side, prefix, assembly in (("ref", "ref", comp[0]), ("qry", "query", comp[1])):
                    values = [row.get(prefix+"_"+key) for key in ("chr", "start", "end")]
                    if all(v in MISSING for v in values):
                        sides[side] = None
                        continue
                    if any(v in MISSING for v in values):
                        raise ValueError(f"incomplete {prefix} coordinates")
                    chrom, a, b = values[0], int(values[1]), int(values[2])
                    if chrom not in lengths[assembly]:
                        raise ValueError(f"unknown sequence {assembly}/{chrom}")
                    if not 0 <= a <= b <= lengths[assembly][chrom]:
                        raise ValueError(f"invalid interval {assembly}/{chrom}:{a}-{b}")
                    geometry = row.get(prefix+"_geometry") or ("breakpoint" if a == b else "interval")
                    sides[side] = dict(species=assembly, chr=chrom, start=a, end=b, geometry=geometry)
                if not any(sides.values()):
                    raise ValueError("event needs at least one coordinate side")
                name = caller or row.get("caller")
                kind = row.get("native_type")
                if not name or not kind or not all(k in row for k in ("id",)):
                    raise ValueError("caller, native_type and id columns are required")
                size = row.get("size_bp")
                size = None if size in MISSING else int(size)
                basis = "reported" if size is not None else "unknown"
                size_side = sides["qry"] if kind == "INS" else sides["ref"]
                if size is None and kind in {"INV", "INV_LIKE", "DEL", "DUP", "INS"} and size_side and size_side["geometry"] == "interval":
                    size = size_side["end"] - size_side["start"]
                    basis = "query_span" if kind == "INS" else "reference_span"
                native = row.get("native_coordinates_json")
                evidence = json.loads(native) if native not in MISSING else {}
                if not isinstance(evidence, dict):
                    raise ValueError("native_coordinates_json must be a JSON object")
                event = dict(id=f"import{source_index}:line{line}:allele{evidence.get('allele_index',1)}",
                    case=f"pair{pair}", pair=pair, reference=comp[0], query=comp[1],
                    caller=name, nativeId=row.get("id"), nativeType=kind,
                    type="DUP" if kind.startswith("DUP:") else kind,
                    status=row.get("filter") or "reported", ref=sides["ref"], qry=sides["qry"],
                    sizeBp=size, sizeBasis=basis,
                    source=dict(file=str(path), line=line), evidence=evidence,
                    imported=True, defaultVisible=row.get("filter") in MISSING or row.get("filter") in {"PASS", "CANDIDATE", "TYPE_SUPPORTED"})
                validate_bundle(dict(schemaVersion=1, events=[event]))
                events.append(event)
                source["count"] += 1
            except (ValueError, KeyError, TypeError) as exc:
                raise ValueError(f"{path}:{line}: {exc}") from exc
    for path in paths:
        read(path, fmt)
    counts = dict(Counter(e["caller"] for e in events))
    return dict(schemaVersion=1, coordinateSystem="0-based half-open", importedFiles=True, events=events,
        assessments=[], cases=[dict(case=f"pair{i}", pair=i, reference=labels[i], query=labels[i+1])
                               for i in range(len(labels)-1)],
        callers=[dict(id=c) for c in counts], minimumStoredSizeBp=0, sources=sources,
        counts=dict(events=len(events), byCaller=counts))


def merge_bundles(imported, runtime):
    """Combine validated input and runtime calls without conflating caller events."""
    from copy import deepcopy
    merged = deepcopy(imported)
    for event in runtime["events"]:
        event = deepcopy(event)
        event["id"] = "runtime:" + event["id"]
        merged["events"].append(event)
    merged["sources"].extend(deepcopy(runtime["sources"]))
    counts = dict(Counter(event["caller"] for event in merged["events"]))
    merged["callers"] = [dict(id=caller) for caller in counts]
    merged["counts"] = dict(events=len(merged["events"]), byCaller=counts)
    return merged


def associate_imported(bundle, blocks, paf_files, evidence_blocks=None):
    """Reuse ribbon matching with native PAF lines; one pass over each source PAF."""
    from .sv_ribbons import _interval_links, _matches, _cigar_indels, _gap_indels
    by_pair = defaultdict(list)
    by_pair_chr = defaultdict(list)
    for block in (blocks if evidence_blocks is None else evidence_blocks):
        if block.get("alignmentId") and 20 <= int(block.get("mapq", 0)) < 255 and block.get("pafType") not in {"S", "i"}:
            by_pair[block["pair"]].append(block)
            by_pair_chr[block["pair"], block["upper"], block["lower"]].append(block)
    indels = {}
    for pair, selected in by_pair.items():
        lookup = {b["pafLine"]: b for b in selected}
        found = defaultdict(list)
        with open_maybe_gzip(paf_files[pair], "rt") as handle:
            for line, text in enumerate(handle, 1):
                block = lookup.get(line)
                if block is not None:
                    for kind, ref, qry, ids in _cigar_indels(block, text.rstrip().split("\t"), 1):
                        found[kind].append((ref, qry, ids))
        chromosomes = defaultdict(list)
        for block in selected:
            chromosomes[block["upper"], block["lower"]].append(block)
        for group in chromosomes.values():
            for kind, ref, qry, ids in _gap_indels(group, 1):
                found[kind].append((ref, qry, ids))
        indels[pair] = found
    visible_ids = {b["alignmentId"] for b in blocks if b.get("alignmentId")}
    links = {}
    for event in bundle["events"]:
        selected = (by_pair_chr[event["pair"], event["ref"]["chr"], event["qry"]["chr"]]
                    if event.get("ref") and event.get("qry") else by_pair[event["pair"]])
        if "_nativeAlignmentIds" in event:
            # Native direct-strand candidates carry authoritative alignment IDs.
            # Do not apply the external-evidence eligibility gate (MAPQ/pafType)
            # to these IDs: all drawn BLOCKS remain valid visible targets.
            ids = [i for i in event["_nativeAlignmentIds"] if i in visible_ids]
        elif event["type"] in {"INS", "DEL"}:
            allowed = {b["alignmentId"] for b in selected}
            ids = [ident for ref, qry, linked in indels.get(event["pair"], {}).get(event["type"], [])
                   if _matches(event["ref"], ref) and _matches(event["qry"], qry)
                   for ident in linked if ident in allowed]
        elif event["type"] in {"BND", "TRA"}:
            ids = []
        else:
            ids = _interval_links(event, selected)
        ids = [i for i in ids if i in visible_ids]
        if ids:
            links[event["id"]] = list(dict.fromkeys(ids))
    bundle["alignmentLinks"] = links


def attach_imports(html_file, bundle, blocks, paf_files, native_events=(), labels=(),
                   evidence_blocks=None, companions=()):
    from .sv_view_assets import SV_VIEW_JS, SV_VIEW_CSS
    from .sv_visualization import attach_overview, attach_complex, attach_centromere, attach_region, bundled_loader
    for native in native_events:
        pair = native.pair
        sides = {}
        for side, assembly in (("ref", labels[pair]), ("qry", labels[pair+1])):
            chrom, start, end = (getattr(native, side+"_"+key) for key in ("chr", "start", "end"))
            sides[side] = None if start is None or end is None else dict(
                species=assembly, chr=chrom, start=start, end=end,
                geometry="breakpoint" if start == end else "interval")
        if not any(sides.values()):
            continue
        bundle["events"].append(dict(id="native:"+str(pair)+":"+native.event_id,
            case=f"pair{pair}", pair=pair, reference=labels[pair], query=labels[pair+1],
            caller="autokys", nativeId=native.event_id, nativeType=native.sv_type,
            type=native.sv_type, status="CANDIDATE", sizeBp=native.size,
            sizeBasis="native_summary", source=dict(file="AutoKyS native detector"),
            evidence=native.evidence, defaultVisible=True, **sides,
            _nativeAlignmentIds=[b["alignmentId"] for b in native.support_blocks if b.get("alignmentId")]))
    bundle["counts"] = dict(events=len(bundle["events"]),
                          byCaller=dict(Counter(e["caller"] for e in bundle["events"])))
    associate_imported(bundle, blocks, paf_files, evidence_blocks)
    html_file = Path(html_file)
    # Overview SV calls are represented only by colouring the existing
    # synteny ribbons.  Do not add caller rails/brackets over the native plot.
    pages = {html_file: attach_overview(html_file.read_text(), draw_intervals=False, color_links=True)}
    for page in companions:
        page = Path(page)
        transform = attach_region if page.name.endswith(".complex.html") else (
            attach_complex if page.name.endswith(".regions.html") else attach_centromere)
        pages[page] = transform(page.read_text())
    def embed(text):
        text = text.replace('<link rel="stylesheet" href="sv_view.css">', '<style>'+SV_VIEW_CSS+'</style>')
        for name, script in (("sv_evidence_data.js", bundled_loader(bundle)), ("sv_view.js", SV_VIEW_JS)):
            text = text.replace(f'<script src="{name}"></script>',
                                '<script>'+script.replace("</script", "<\\/script")+'</script>')
        return text
    for path, text in pages.items():
        marker = '<script type="application/json" id="catalog">'
        if marker in text:
            before, tail = text.split(marker, 1)
            raw, after = tail.split("</script>", 1)
            catalog = json.loads(raw)
            catalog["frame"] = [embed(part) for part in catalog["frame"]]
            payload = json.dumps(catalog, ensure_ascii=True).replace("<", "\\u003c")
            text = before + marker + payload + "</script>" + after
        path.write_text(embed(text), encoding="utf-8")
    output = html_file.parent / (html_file.name.removesuffix(".multi_synteny.html") + ".imported_sv.json")
    output.write_text(json.dumps(bundle, ensure_ascii=True, allow_nan=False, indent=2))
