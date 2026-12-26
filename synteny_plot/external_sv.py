"""Optional assembly SV callers; their calls are not AutoKyS block labels."""

import csv
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile
from contextlib import nullcontext
from pathlib import Path

from .utils import open_maybe_gzip
from .sv_validation import _vcf_fields, check_header, coordinate, fingerprint
from .fasta import is_fasta_input, read_fasta_records
from .paf import iter_paf_records, paf_role_matches, sequence_lengths, validate_paf_cigar
from .assembly_callers import ASSEMBLY_CALLERS, EXECUTABLES, add_options, requests, run_pair


CALLERS = ("syri", "svim-asm", *ASSEMBLY_CALLERS)
FIELDS = ("pair", "reference", "query", "caller", "native_type", "id", "filter",
          "ref_chr", "ref_start", "ref_end", "query_chr", "query_start", "query_end",
          "ref_geometry", "query_geometry", "size_bp", "native_coordinates_json")
SYRI_EVENTS = {"INV", "TRANS", "INVTR", "DUP", "INVDP", "CTX", "INVTX", "INS", "DEL", "HDR", "TDM", "CPG", "CPL"}
SYRI_NON_EVENTS = {"SYN", "NOTAL", "SNP", "SYNAL", "INVAL", "TRANSAL", "INVTRAL", "DUPAL", "INVDPAL"}
EQX_CIGAR = re.compile(r"(?:[1-9][0-9]*[=XID])+")


def add_caller_options(parser):
    parser.add_argument("--sv-caller", choices=CALLERS, action="append", default=None,
                        help="Supported external SV callers: %(choices)s. "
                             "External choices automatically run assembly-based tools and plot their results. "
                             "Repeat --sv-caller for separate caller layers (no consensus calling). "
                             "Dependencies must be installed. dipcall also needs --sv-query-hap2; PAV needs --pav-dir.")
    parser.add_argument("--syri-bin", default="syri", help="SyRI executable.")
    parser.add_argument("--svim-asm-bin", default="svim-asm", help="SVIM-asm executable.")
    parser.add_argument("--sv-samtools", default="samtools", help="SAMtools executable for SVIM-asm.")
    parser.add_argument("--sv-alignment-preset", choices=("asm5", "asm10", "asm20"), default=None,
                        help="SVIM-asm and paftools realignment preset (default: selected assembly preset, or asm5 for supplied PAF).")
    parser.add_argument("--svim-asm-max-size", type=int, default=None,
                        help="Optional upstream max_sv_size override (bp); upstream default is 100000 bp.")
    add_options(parser)


def prepare_callers(args, genome_paths):
    callers = tuple(dict.fromkeys(args.sv_caller or ()))
    if not set(callers) <= set(CALLERS):
        raise ValueError("Only external SV callers are supported: " + ", ".join(CALLERS))
    if callers and not all(map(is_fasta_input, genome_paths)):
        raise ValueError("External SV callers require assembly FASTAs, including when --pafs is supplied; .fai/BED are not sequences.")
    if args.svim_asm_max_size is not None and args.svim_asm_max_size < 40:
        raise ValueError("--svim-asm-max-size must be >=40 bp (upstream minimum SV size).")
    requested = {}
    if "syri" in callers:
        requested["syri"] = args.syri_bin
    if "svim-asm" in callers:
        requested.update({"svim-asm": args.svim_asm_bin, "minimap2": args.minimap2, "samtools": args.sv_samtools})
    requested.update(requests(callers, args, genome_paths))
    paths = {}
    for key, name in requested.items():
        exe = shutil.which(str(Path(name).expanduser()))
        if key == "paftools" and not exe and Path(name).expanduser().is_file():
            exe = str(Path(name).expanduser().resolve())
        if not exe:
            raise ValueError(f"Requested SV dependency not found: {key} ({name}). Install it or pass its executable path.")
        paths[key] = str(Path(exe).absolute())
    return callers, paths


def validate_syri_paf(path, reference=None, query=None, *, audit=None):
    """Check PAF geometry/CIGAR and, with FASTAs, prove fixed target/query roles.

    Path-only use is syntax validation, not permission to run SyRI. Every row
    must be compatible with target=reference/query=query and incompatible with
    swapped roles. Name/length evidence verifies roles, not sequence provenance
    or biological accuracy. Ambiguous same-name/same-length inputs fail closed.
    """
    report = audit if audit is not None else {}
    report.update(status="validating", records=0, roles_verified=False,
                  role_evidence="unverified", target="reference", query="query")
    report.pop("error", None)
    try:
        if (reference is None) != (query is None):
            raise ValueError("Supply both reference and query FASTAs for SyRI role validation")
        lengths = None
        if reference is not None:
            if not all(is_fasta_input(p) for p in (reference, query)):
                raise ValueError("SyRI role validation requires actual reference and query FASTAs")
            lengths = [sequence_lengths({r["seq_id"]: r["length"] for r in read_fasta_records(p)}, str(p))
                       for p in (reference, query)]
            report.update(reference_fasta=str(reference), query_fasta=str(query))
        for lineno, row in iter_paf_records(path):
            context = f"SyRI PAF {path}:{lineno}"
            cgs = [v[5:] for v in row["tags"] if v.startswith("cg:Z:")]
            if len(cgs) != 1 or not EQX_CIGAR.fullmatch(cgs[0]) or "=" not in cgs[0]:
                raise ValueError(f"{context} requires one =/X CIGAR; regenerate with minimap2 -c --eqx. Do not substitute M with =.")
            validate_paf_cigar(row, context)
            if lengths is not None:
                normal, reverse = paf_role_matches(row, *lengths)
                if not normal:
                    reason = "reversed target/reference and query roles" if reverse else "sequence name/length mismatch with FASTAs"
                    raise ValueError(f"{context}: {reason}; regenerate as minimap2 -c --eqx reference.fa query.fa. "
                                     "The raw PAF cannot be axis-swapped safely for SyRI.")
                if reverse:
                    raise ValueError(f"{context}: ambiguous target/reference and query roles (names and lengths fit both FASTAs); "
                                     "no safe role proof. Use distinguishable sequence IDs and regenerate the PAF.")
            report["records"] += 1
        if not report["records"]:
            raise ValueError(f"SyRI PAF is empty: {path}")
        report.update(status="ok", roles_verified=lengths is not None,
                      role_evidence="unique_fasta_names_and_lengths_per_row" if lengths is not None else "unverified")
    except (OSError, ValueError, RuntimeError) as exc:
        report.update(status="rejected", error=str(exc))
        raise
    return report


def _syri_span(a, b):
    if a in {"-", "."} and b in {"-", "."}:
        return "", ""
    lo, hi = sorted((coordinate(a, "SyRI coordinate"), coordinate(b, "SyRI coordinate")))
    return lo - 1, hi


def parse_syri(path, *, include_details=False, audit=None, lengths=None):
    """Normalize syri.out spans and remove the padding from SyRI 1.8 indels."""
    with open_maybe_gzip(path, "rt") as src:
        recognized = False
        for lineno, line in enumerate(src, 1):
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) < 11:
                raise ValueError(f"Malformed SyRI row in {path}:{lineno}")
            if audit is not None:
                audit["input_records"] += 1
            kind = f[10]
            if kind in SYRI_NON_EVENTS:
                # SYN, alignment-detail and unaligned rows are counted, not imported.
                if audit is not None:
                    audit["skipped_non_event_rows"] = audit.get("skipped_non_event_rows", 0) + 1
                    audit["coordinate_validation_scope"] = "event_rows_only"
                recognized = True
                continue
            if kind not in SYRI_EVENTS:
                raise ValueError(f"Unsupported SyRI annotation {kind!r} in {path}:{lineno}")
            recognized = True
            try:
                ref, query = _syri_span(f[1], f[2]), _syri_span(f[6], f[7])
            except ValueError as exc:
                raise ValueError(f"Invalid or incomplete SyRI coordinate in {path}:{lineno}") from exc
            if any(value != "" and value < 0 for value in (*ref, *query)):
                raise ValueError(f"Invalid 1-based SyRI coordinate in {path}:{lineno}")
            if lengths is not None:
                for chrom, span, sizes in ((f[0], ref, lengths[0]), (f[5], query, lengths[1])):
                    if span[0] != "" and (chrom not in sizes or span[1] > sizes[chrom]):
                        raise ValueError(f"{path}:{lineno}: SyRI event outside assembly bounds for {chrom}")
            if kind in {"INS", "DEL"}:
                anchor, padded = (ref, query) if kind == "INS" else (query, ref)
                if ((anchor[0] != "" and anchor[1] - anchor[0] != 1) or
                        (padded[0] != "" and padded[1] - padded[0] <= 1)):
                    raise ValueError(f"{path}:{lineno}: invalid SyRI {kind} anchor or padded span")
            reversed_query = "INV" in f[9]
            if kind == "INS":
                anchor = ref[1]
                ref = (anchor, anchor)
                if query[0] != "":
                    query = (query[0], query[1] - 1) if reversed_query else (query[0] + 1, query[1])
            if kind == "DEL":
                if ref[0] != "":
                    ref = (ref[0] + 1, ref[1])
                anchor = query[0] if reversed_query else query[1]
                query = (anchor, anchor)
            event = (kind, f[8], ".", f[0], *ref, f[5], *query)
            if not include_details:
                yield event
                continue
            rg = _geometry(ref)
            qg = _geometry(query)
            size = (query[1] - query[0] if kind == "INS" and qg == "interval" else
                    ref[1] - ref[0] if rg == "interval" else "")
            native = dict(line=lineno, coordinate_system="SyRI 1-based inclusive",
                          ref_chr=f[0], ref_start=f[1], ref_end=f[2], query_chr=f[5],
                          query_start=f[6], query_end=f[7], parent=f[9])
            yield (*event, rg, qg, size, json.dumps(native, separators=(",", ":")))
        if not recognized:
            raise ValueError(f"No SyRI records in {path}")


def _geometry(span):
    if "" in span:
        return ""
    return "breakpoint" if span[0] == span[1] else "interval"


def _optional_info_int(tags, name):
    val = tags.get(name)
    return None if val in {None, "."} else int(val)


def _breakend(pos, alt):
    match = re.fullmatch(r"([ACGTNacgtn]*)([\[\]])([^\[\]]+):([0-9]+)\2([ACGTNacgtn]*)", alt)
    if match:
        lead, bracket, chromosome, remote, trail = match.groups()
        remote = int(remote)
        if not (bool(lead) ^ bool(trail)) or remote < 1:
            raise ValueError("invalid paired BND ALT")
        local_side = "after" if lead else "before"
        remote_side = "before" if bracket == "[" else "after"
        mate = dict(chromosome=chromosome, pos_1based=remote,
                    boundary=remote - (remote_side == "before"), side=remote_side)
        return pos - (not lead), dict(local_side=local_side, remote_reference=mate)
    if re.fullmatch(r"(?:[ACGTNacgtn]+\.|\.[ACGTNacgtn]+)", alt):
        low = alt.startswith(".")
        return pos - low, dict(local_side="before" if low else "after")
    raise ValueError("invalid BND ALT")


def _svim_coordinates(kind, pos, ref, alt, end, svlen):
    """Decode SVIM-asm's event-specific conventions, including its POS=1 clamp."""
    if pos < 1 or "," in alt:
        raise ValueError("expected positive POS and a single ALT allele")
    if kind == "BND":
        if end not in {None, pos} or svlen not in {None, 0}:
            raise ValueError("END/SVLEN do not describe a BND span")
        boundary, details = _breakend(pos, alt)
        return boundary, boundary, "", details
    symbolic = alt.startswith("<")
    if symbolic and alt != f"<{kind}>":
        raise ValueError("symbolic ALT disagrees with SVTYPE")
    if not symbolic and not (re.fullmatch(r"[ACGTNacgtn]*", ref) and
                             re.fullmatch(r"[ACGTNacgtn]*", alt)):
        raise ValueError("invalid explicit allele")
    ref, alt = ref.upper(), alt.upper()
    delta = None if symbolic else len(alt) - len(ref)
    if kind == "DEL":
        if end is None:
            if symbolic and svlen is None:
                raise ValueError("symbolic DEL requires END or SVLEN")
            end = pos - (svlen if symbolic else delta)
            if not symbolic and pos == 1 and not alt:
                end -= 1
        length = -delta if delta is not None else (-svlen if svlen is not None else end - pos)
        start = end - length
        if (length <= 0 or start < 0 or max(1, start) != pos or
                svlen not in {None, -length}):
            raise ValueError("DEL POS/END/SVLEN or allele length disagree")
        if not symbolic:
            if start == 0:
                valid = not alt or (len(alt) == 1 and ref.endswith(alt))
            else:
                valid = len(alt) == 1 and ref.startswith(alt)
            if not valid:
                raise ValueError("DEL sequence alleles lack the expected padding")
        return start, end, length, {}
    if kind == "INS":
        length = svlen if symbolic else delta
        if length is not None and length <= 0 or svlen not in {None, length}:
            raise ValueError("INS SVLEN or allele length disagree")
        boundary = pos if end is None else end
        if boundary > pos:
            # SVIM-asm can encode tandem copies as INS, with POS/END delimiting
            # the source interval and the insertion site at its right edge.
            unit = end - pos + 1
            if length is None or length % unit or (
                    not symbolic and (len(ref) != unit or alt != ref * (1 + length // unit))):
                raise ValueError("INS POS/END disagree with tandem-copy encoding")
            return boundary, boundary, length, dict(tandem_source=[pos - 1, end])
        if not symbolic and not ref and pos == 1 and end is None:
            boundary = 0
        if (max(1, boundary) != pos or boundary < 0 or
                (not symbolic and not ((boundary == 0 and (not ref or len(ref) == 1 and alt.endswith(ref))) or
                                       (boundary > 0 and len(ref) == 1 and alt.startswith(ref))))):
            raise ValueError("INS POS/END or padding disagree")
        return boundary, boundary, length if length is not None else "", {}
    if kind != "INV" and kind != "DUP" and not kind.startswith("DUP:"):
        raise ValueError(f"unsupported SVIM-asm type {kind}")
    start = pos - 1
    if end is None:
        span = svlen if symbolic else len(ref)
        if span is None:
            raise ValueError(f"{kind} requires END or SVLEN")
        end = start + span
    span = end - start
    if span <= 0 or svlen not in {None, span}:
        raise ValueError(f"{kind} POS/END/SVLEN disagree")
    if not symbolic and (len(ref) != span or (kind == "INV" and delta != 0) or
                         (kind.startswith("DUP") and (delta < span or delta % span or
                          alt != ref * (1 + delta // span)))):
        raise ValueError(f"{kind} explicit alleles disagree with interval")
    return start, end, span, {}


def parse_svim(path, *, include_details=False, audit=None, lengths=None):
    with open_maybe_gzip(path, "rt") as src:
        header = None
        for lineno, line in enumerate(src, 1):
            if line.startswith("#CHROM\t"):
                columns = line.rstrip("\r\n").split("\t")
                try:
                    check_header(columns)
                except ValueError as exc:
                    raise ValueError(f"SVIM-asm VCF {path}:{lineno}: {exc}") from exc
                if header is not None:
                    raise ValueError(f"Invalid SVIM-asm VCF header in {path}:{lineno}")
                header = columns
            if line.startswith("#") or not line.strip():
                continue
            try:
                fields = line.rstrip("\r\n").split("\t")
                if not header or len(fields) != len(header):
                    raise ValueError("missing VCF header or inconsistent column count")
                chrom, pos, name, ref, alt, _, filt, info = fields[:8]
                if audit is not None:
                    audit["input_records"] += 1
                pos = coordinate(pos, "POS")
                if lengths is not None and (chrom not in lengths[0] or
                                            pos + max(1, len(ref)) - 1 > lengths[0][chrom]):
                    raise ValueError(f"SVIM-asm REF outside assembly bounds for {chrom}")
                tags = _vcf_fields(filt, info)
                kind = tags["SVTYPE"]
                end = _optional_info_int(tags, "END")
                svlen = _optional_info_int(tags, "SVLEN")
                start, stop, size, extra = _svim_coordinates(kind, int(pos), ref, alt, end, svlen)
                event = (kind, name, filt, chrom, start, stop, "", "", "")
                if include_details:
                    native = dict(line=lineno, coordinate_system="SVIM-asm VCF",
                                  chromosome=chrom, pos=pos, end=end, svlen=svlen,
                                  record=dict(zip(header, fields)),
                                  allele_encoding=("breakend" if kind == "BND" else
                                                   "symbolic" if alt.startswith("<") else "sequence"),
                                  **extra)
                    event = (*event, _geometry((start, stop)), "", size,
                             json.dumps(native, separators=(",", ":")))
                yield event
            except (ValueError, KeyError) as exc:
                raise ValueError(f"SVIM-asm VCF {path}:{lineno}: {exc}") from exc
        if not header:
            raise ValueError(f"Missing VCF header: {path}")


def _run(argv, work, manifest, *, stdout="stdout.log", stdin=None):
    argv = list(map(str, argv))
    manifest["commands"].append(argv)
    print(f"[external SV] {argv[0]} ({work})", file=sys.stderr)
    env = os.environ.copy()
    # Nested tools (e.g. nucdiff -> nucmer) must use explicitly selected binaries,
    # even if an executable path has a nonstandard basename or another env is active.
    dependencies = manifest.get("dependencies", {})
    if dependencies:
        local_bin = work / ".dependency-bin"
        local_bin.mkdir(exist_ok=True)
        for key, filename in dependencies.items():
            alias = local_bin / EXECUTABLES.get(key, key)
            if not alias.exists() and not alias.is_symlink():
                alias.symlink_to(Path(filename).resolve())
        env["PATH"] = os.pathsep.join([str(local_bin), env.get("PATH", "")])
        manifest["dependency_path_directory"] = str(local_bin)
    directories = list(dict.fromkeys([str(Path(argv[0]).parent),
                                     *(str(Path(p).parent) for p in manifest.get("dependencies", {}).values())]))
    env.update(PATH=os.pathsep.join([*([str(local_bin)] if dependencies else []),
                                  *directories, env.get("PATH", "")]), LC_ALL="C")
    with (work / stdout).open("ab") as out, (work / "stderr.log").open("ab") as err, \
            (Path(stdin).open("rb") if stdin is not None else nullcontext(None)) as inp:
        proc = subprocess.run(argv, cwd=work, stdin=inp, stdout=out, stderr=err, env=env, check=False)
    if proc.returncode:
        raise RuntimeError(f"{argv[0]} exited {proc.returncode}; see {work / 'stderr.log'}")


def _call_pair(caller, ref, qry, paf, preset, args, exes, work, manifest, *, lengths=None):
    manifest["commands"] = []
    if caller in ASSEMBLY_CALLERS:
        return run_pair(caller, ref, qry, preset, args, exes, work, manifest, _run,
                        reference_lengths=lengths[0] if lengths else None)
    if caller == "syri":
        manifest["paf_validation"] = {}
        validate_syri_paf(paf, ref, qry, audit=manifest["paf_validation"])
    # Even the version probe is deferred until SyRI input/role validation passes.
    probe = subprocess.run([exes[caller], "--version"], cwd=work, stdout=subprocess.PIPE,
                           stderr=subprocess.STDOUT, encoding="utf-8", errors="replace", check=False)
    version_lines = probe.stdout.splitlines()
    manifest["caller_version"] = version_lines[0] if probe.returncode == 0 and version_lines else None
    def uncompress(path, filename):
        if not str(path).endswith(".gz"):
            return path
        destination = work / filename
        with gzip.open(path, "rb") as src, destination.open("wb") as dst:
            shutil.copyfileobj(src, dst)
        manifest.setdefault("decompressed_inputs", []).append(dict(source=str(path), destination=str(destination)))
        return destination

    ref = uncompress(ref, "ref.fa")
    if caller == "syri":
        qry = uncompress(qry, "query.fa")
        paf = uncompress(paf, "input.paf")
        _run([exes[caller], "-c", paf, "-F", "P", "-r", ref, "-q", qry,
              "--dir", str(work) + "/", "--nc", max(1, args.threads), "--nosnp"], work, manifest)
        expected = work / "syri.out"
        parser = parse_syri
    else:
        preset = args.sv_alignment_preset or (preset if preset in {"asm5", "asm10", "asm20"} else "asm5")
        n = max(1, args.threads)
        _run([exes["minimap2"], "-ax", preset, "--secondary=no", "--eqx", "--cs", "-t", n, ref, qry],
             work, manifest, stdout="alignments.sam")
        bam = work / "alignments.bam"
        _run([exes["samtools"], "sort", "-@", n - 1, "-o", bam, work / "alignments.sam"], work, manifest)
        _run([exes["samtools"], "index", bam], work, manifest)
        # Build a fresh run-local index. A .fai beside the input may be stale.
        local_ref = work / "reference.fa"
        local_ref.symlink_to(ref)
        _run([exes["samtools"], "faidx", local_ref], work, manifest)
        ref = local_ref
        cmd = [exes[caller], "haploid", "--symbolic_alleles"]
        if args.svim_asm_max_size is not None:
            cmd.extend(["--max_sv_size", args.svim_asm_max_size])
        _run([*cmd, work, bam, ref], work, manifest)
        expected = work / "variants.vcf"
        parser = parse_svim
    if not expected.is_file() or not expected.stat().st_size:
        raise RuntimeError(f"{caller} did not produce {expected.name}; see {work / 'stderr.log'}")
    manifest["native_output"] = str(expected)
    manifest["input_records"] = 0
    return parser(expected, include_details=True, audit=manifest, lengths=lengths)


def run_external_callers(callers, exes, gen, labels, inputs, args, out_prefix, *, records_all=None):
    if not set(callers) <= set(CALLERS):
        raise ValueError("Unsupported external caller")
    callers = tuple(dict.fromkeys(callers))
    if not callers:
        return
    if len(gen) < 2 or len(gen) != len(labels) or len(set(labels)) != len(labels):
        raise ValueError("External SV calls require a unique label for every assembly and at least one pair")
    gen = [str(Path(path).resolve()) for path in gen]
    from .sv_import import _coordinate_sides, _validate_remote
    if records_all is None:
        records_all = [read_fasta_records(path) for path in gen]
    if len(records_all) != len(gen):
        raise ValueError("Missing assembly inventory for external SV calls")
    lengths = {label: {r["seq_id"]: r["length"] for r in inventory}
               for label, inventory in zip(labels, records_all)}
    root = Path(str(out_prefix) + ".external_sv").resolve()
    root.mkdir(exist_ok=True)
    work = Path(tempfile.mkdtemp(prefix="run-", dir=root))
    manifest = []
    table = work / "calls.tsv.partial"
    manifest_path = work / "runs.json"
    with table.open("w", newline="") as dst:
        writer = csv.writer(dst, delimiter="\t", lineterminator="\n")
        writer.writerow(FIELDS)
        for i in range(len(gen) - 1):
            paf, preset = inputs.get(i, (None, None))
            if paf is not None:
                paf = str(Path(paf).resolve())
            for caller in callers:
                pair_dir = work / f"pair{i}.{caller}"
                pair_dir.mkdir()
                row = {"pair": i, "caller": caller, "reference": gen[i], "query": gen[i+1],
                       "caller_version": None, "commands": [],
                       "input_paf": str(paf) if caller == "syri" else None,
                       "alignment_scope": "unfiltered_selected_paf" if caller == "syri" else "independent_minimap2_sam"}
                manifest.append(row)
                try:
                    if caller == "syri" and paf is None:
                        raise ValueError("No PAF selected by AutoKyS for this pair.")
                    count = 0
                    comparison = (labels[i], labels[i+1])
                    for event in _call_pair(caller, gen[i], gen[i+1], paf, preset, args, exes, pair_dir, row,
                                            lengths=tuple(lengths[x] for x in comparison)):
                        fields = (i, *comparison, caller, *event)
                        normalized = dict(zip(FIELDS, fields))
                        _coordinate_sides(normalized, comparison, lengths)
                        _validate_remote(json.loads(normalized["native_coordinates_json"]), comparison, lengths)
                        writer.writerow(fields)
                        count += 1
                    if "native_output" in row:
                        files = [row["native_output"], *row.get("additional_native_outputs", ())]
                        row["native_sha256"] = {Path(f).name: fingerprint(Path(f)) for f in files}
                    row.update(status="ok", calls=count)
                except (OSError, ValueError, RuntimeError, KeyError, csv.Error, EOFError) as exc:
                    row.update(status="failed", error=str(exc))
                finally:
                    manifest_path.write_text(json.dumps(manifest, indent=2) + "\n")
    if any(r["status"] == "failed" for r in manifest):
        raise RuntimeError(f"External SV caller failure; inspect {manifest_path}. Failed pairs are not zero-call results.")
    table = table.rename(work / "calls.tsv")
    print(f"[external SV results] {table}", file=sys.stderr)
    return table
