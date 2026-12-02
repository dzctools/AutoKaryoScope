#!/usr/bin/env python3
# -*- coding: utf-8 -*-

"""
draw_synteny_from_seqid.py

Two modes:

1) Default seqid mode
   Use a 4/5-line seqid file to draw synteny for selected chromosomes.

   seqid format:
     line1: top fasta names, comma-separated
     line2: bottom fasta names, comma-separated
     line3: directory of top fasta files
     line4: directory of bottom fasta files
     line5 optional: chromosomes to flip in the plot
                    default unlabelled names mean top group
                    examples:
                      chr1,chr2
                      top:chr1,chr2;bottom:chr3

2) Whole-genome mode
   Use --whole-genome --top-genome genomeA.fa --bottom-genome genomeB.fa.
   The script runs minimap2 once, then draws one synteny plot per top chromosome.
   Use --turn chr1,chr2 to flip selected top chromosomes in plot only.
   Use --turn 'top:chr1,chr2;bottom:chr3' for explicit groups.

Notes:
  - The first genome/group is plotted on top and used as minimap2 target.
  - The second genome/group is plotted on bottom and used as minimap2 query.
  - Flipping is a display-only coordinate transform; FASTA and PAF are not modified.
"""

import argparse
import gzip
import shutil
import subprocess
import sys
from pathlib import Path
from collections import defaultdict
from multiprocessing import Pool

import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams.update({
    "figure.facecolor": "white",
    "axes.facecolor": "white",
    "savefig.facecolor": "white",
    "savefig.edgecolor": "white",
})
import matplotlib.pyplot as plt

from matplotlib.path import Path as MplPath
from matplotlib.patches import PathPatch, FancyBboxPatch
from matplotlib.lines import Line2D


# ============================================================
# Basic helpers
# ============================================================

def clean_token(x):
    return x.strip().strip(",").strip()


def open_maybe_gzip(path, mode="rt"):
    path = Path(path)
    if str(path).endswith(".gz"):
        return gzip.open(path, mode)
    return path.open(mode)


def strip_fasta_suffix(filename):
    s = filename
    for suffix in [".gz", ".fa", ".fasta", ".fna", ".fas"]:
        if s.endswith(suffix):
            s = s[: -len(suffix)]
    return s


def fmt_bp(x):
    x = float(x)
    if x >= 1e9:
        return f"{x / 1e9:.2f} Gb"
    if x >= 1e6:
        return f"{x / 1e6:.1f} Mb"
    if x >= 1e3:
        return f"{x / 1e3:.1f} kb"
    return f"{int(x)} bp"


def safe_name(s):
    s = str(s)
    bad = ["/", "\\", " ", "\t", ":", ";", ",", "|", "(", ")", "[", "]", "{", "}"]
    for b in bad:
        s = s.replace(b, "_")
    while "__" in s:
        s = s.replace("__", "_")
    return s.strip("_") or "synteny"


def invert_strand(strand):
    return "-" if strand == "+" else "+"


def create_figure(fig_width, fig_height):
    """Compatible with both newer and older matplotlib versions."""
    try:
        return plt.subplots(figsize=(fig_width, fig_height), layout="constrained")
    except TypeError:
        return plt.subplots(figsize=(fig_width, fig_height), constrained_layout=True)


# ============================================================
# Input parsing
# ============================================================

def resolve_fasta_path(name, directory):
    directory = Path(directory)
    candidates = [
        directory / name,
        directory / f"{name}.fa",
        directory / f"{name}.fasta",
        directory / f"{name}.fna",
        directory / f"{name}.fas",
        directory / f"{name}.fa.gz",
        directory / f"{name}.fasta.gz",
        directory / f"{name}.fna.gz",
        directory / f"{name}.fas.gz",
    ]

    for p in candidates:
        if p.exists() and p.is_file():
            return p.resolve()

    raise FileNotFoundError(
        f"Cannot find FASTA for '{name}' in {directory}\n"
        "Tried:\n  " + "\n  ".join(str(x) for x in candidates)
    )


def parse_seqid_file(seqid_file):
    """
    4-line format:
      line1: top fasta names, comma-separated
      line2: bottom fasta names, comma-separated
      line3: top fasta directory
      line4: bottom fasta directory

    Optional line5:
      default top reversed names:
        chr1,chr15
      advanced:
        top:chr1,chr15;bottom:chr2,chr3
    """
    seqid_file = Path(seqid_file)
    if not seqid_file.exists():
        raise FileNotFoundError(f"seqid file not found: {seqid_file}")

    lines = []
    with seqid_file.open() as f:
        for line in f:
            line = line.strip()
            if line and not line.startswith("#"):
                lines.append(line)

    if len(lines) not in [4, 5]:
        raise ValueError(
            f"seqid file must contain 4 or 5 non-empty lines, but got {len(lines)}.\n"
            "Format:\n"
            "  line1: top fasta names, comma-separated\n"
            "  line2: bottom fasta names, comma-separated\n"
            "  line3: top fasta directory\n"
            "  line4: bottom fasta directory\n"
            "  line5 optional: chromosomes to flip; default unlabelled names mean top group"
        )

    top_names = [clean_token(x) for x in lines[0].split(",") if clean_token(x)]
    bottom_names = [clean_token(x) for x in lines[1].split(",") if clean_token(x)]
    top_dir = Path(lines[2]).expanduser().resolve()
    bottom_dir = Path(lines[3]).expanduser().resolve()
    reverse_spec = lines[4] if len(lines) == 5 else ""

    if not top_names:
        raise ValueError("line1 has no top fasta name.")
    if not bottom_names:
        raise ValueError("line2 has no bottom fasta name.")
    if not top_dir.exists():
        raise FileNotFoundError(f"top directory not found: {top_dir}")
    if not bottom_dir.exists():
        raise FileNotFoundError(f"bottom directory not found: {bottom_dir}")

    return top_names, bottom_names, top_dir, bottom_dir, reverse_spec


def parse_turn_spec(turn_spec):
    """
    Return two sets: names to flip in top group and bottom group.

    Supported syntax:
      ""
      "none"
      "chr1,chr2"                         # default top group
      "top:chr1,chr2;bottom:chr3,chr4"
      "bottom:chr1,chr2"
    """
    turn_spec = (turn_spec or "").strip()
    if not turn_spec:
        return set(), set()

    if turn_spec.lower() in {"none", "na", "null", "-", "default"}:
        return set(), set()

    turn_top = set()
    turn_bottom = set()

    if "top:" in turn_spec or "bottom:" in turn_spec:
        sections = [x.strip() for x in turn_spec.split(";") if x.strip()]
        for sec in sections:
            if sec.startswith("top:"):
                vals = sec.replace("top:", "", 1)
                turn_top.update(clean_token(x) for x in vals.split(",") if clean_token(x))
            elif sec.startswith("bottom:"):
                vals = sec.replace("bottom:", "", 1)
                turn_bottom.update(clean_token(x) for x in vals.split(",") if clean_token(x))
            else:
                # unlabelled section falls back to top
                turn_top.update(clean_token(x) for x in sec.split(",") if clean_token(x))
    else:
        # default: unlabelled names mean top group
        turn_top.update(clean_token(x) for x in turn_spec.split(",") if clean_token(x))

    return turn_top, turn_bottom


def read_fasta_records(fasta_files, input_names=None, label_source="header"):
    """
    Return list of records:
      seq_id: actual FASTA header first token
      length: sequence length
      fasta: source file path
      file_stem: FASTA file name without suffix
      input_name: name from seqid line or genome file name
      display: label used in plot
    """
    records = []
    input_names = input_names or [None] * len(fasta_files)

    for fasta, input_name in zip(fasta_files, input_names):
        fasta = Path(fasta)
        file_stem = strip_fasta_suffix(fasta.name)

        name = None
        length = 0
        rec_index = 0

        with open_maybe_gzip(fasta, "rt") as f:
            for line in f:
                line = line.rstrip("\n")
                if not line:
                    continue

                if line.startswith(">"):
                    if name is not None:
                        rec_index += 1
                        display = file_stem if label_source == "file" and rec_index == 1 else name
                        records.append({
                            "seq_id": name,
                            "length": length,
                            "fasta": str(fasta),
                            "file_stem": file_stem,
                            "input_name": input_name,
                            "display": display,
                        })

                    name = line[1:].split()[0]
                    length = 0
                else:
                    length += len(line.strip())

        if name is not None:
            rec_index += 1
            display = file_stem if label_source == "file" and rec_index == 1 else name
            records.append({
                "seq_id": name,
                "length": length,
                "fasta": str(fasta),
                "file_stem": file_stem,
                "input_name": input_name,
                "display": display,
            })

    if not records:
        raise RuntimeError("No FASTA records found.")

    seq_ids = [r["seq_id"] for r in records]
    duplicated = sorted(set(x for x in seq_ids if seq_ids.count(x) > 1))
    if duplicated:
        raise ValueError(
            "Duplicated FASTA sequence IDs detected. PAF will be ambiguous.\n"
            f"Duplicated IDs: {duplicated[:20]}"
        )

    return records


def merge_fastas(input_fastas, output_fasta):
    output_fasta = Path(output_fasta)
    with output_fasta.open("w") as out:
        for fa in input_fastas:
            fa = Path(fa)
            with open_maybe_gzip(fa, "rt") as f:
                last = ""
                for line in f:
                    last = line
                    out.write(line)
                if last and not last.endswith("\n"):
                    out.write("\n")


def match_turn_records(records, turn_names, side_label):
    """
    Names in --turn or seqid line5 can match any of:
      seq_id, file_stem, display, input_name.
    """
    turn_ids = set()
    unmatched = set(turn_names)

    for r in records:
        aliases = {
            str(r["seq_id"]),
            str(r["file_stem"]),
            str(r["display"]),
        }
        if r.get("input_name") is not None:
            aliases.add(str(r["input_name"]))

        hit = aliases.intersection(turn_names)
        if hit:
            turn_ids.add(r["seq_id"])
            unmatched -= hit

    if unmatched:
        print(
            f"[warning] unmatched --turn names in {side_label}: {', '.join(sorted(unmatched))}",
            file=sys.stderr,
        )

    return turn_ids


def safe_prefix_from_seqid(top_names, bottom_names):
    s = f"{'_'.join(top_names)}_vs_{'_'.join(bottom_names)}"
    s = safe_name(s)
    if len(s) > 160:
        s = s[:160]
    return s


# ============================================================
# Minimap2 and PAF
# ============================================================

def run_minimap2(target_fa, query_fa, paf_out,
                 minimap2="minimap2",
                 threads=16,
                 preset="asm5",
                 force=False):
    paf_out = Path(paf_out)

    if paf_out.exists() and paf_out.stat().st_size > 0 and not force:
        print(f"[reuse] Existing PAF: {paf_out}", file=sys.stderr)
        return

    if shutil.which(minimap2) is None:
        raise RuntimeError(
            f"Cannot find minimap2: {minimap2}\n"
            "Use --minimap2 /path/to/minimap2 or load minimap2 into PATH."
        )

    cmd = [
        minimap2,
        "-x", preset,
        "--secondary=no",
        "-t", str(threads),
        str(target_fa),
        str(query_fa),
    ]

    print("[run]", " ".join(cmd), ">", paf_out, file=sys.stderr)
    with paf_out.open("w") as out:
        subprocess.run(cmd, stdout=out, stderr=sys.stderr, check=True)


def parse_paf(paf_file, top_seq_ids=None, bottom_seq_ids=None,
              min_block=10000,
              min_mapq=0,
              min_identity=0.70):
    """
    minimap2 PAF fields:
      col 1  query name    -> bottom group
      col 6  target name   -> top group
    """
    top_seq_ids = set(top_seq_ids) if top_seq_ids is not None else None
    bottom_seq_ids = set(bottom_seq_ids) if bottom_seq_ids is not None else None
    blocks = []

    with Path(paf_file).open() as f:
        for line in f:
            if not line.strip():
                continue

            p = line.rstrip("\n").split("\t")
            if len(p) < 12:
                continue

            qname = p[0]
            qlen = int(p[1])
            qstart = int(p[2])
            qend = int(p[3])
            strand = p[4]
            tname = p[5]
            tlen = int(p[6])
            tstart = int(p[7])
            tend = int(p[8])
            nmatch = int(p[9])
            alnlen = int(p[10])
            mapq = int(p[11])

            if top_seq_ids is not None and tname not in top_seq_ids:
                continue
            if bottom_seq_ids is not None and qname not in bottom_seq_ids:
                continue
            if alnlen < min_block:
                continue
            if mapq < min_mapq:
                continue

            identity = nmatch / alnlen if alnlen > 0 else 0.0
            if identity < min_identity:
                continue

            blocks.append({
                "top": tname,
                "top_len": tlen,
                "top_start": tstart,
                "top_end": tend,
                "bottom": qname,
                "bottom_len": qlen,
                "bottom_start": qstart,
                "bottom_end": qend,
                "strand": strand,
                "nmatch": nmatch,
                "alnlen": alnlen,
                "mapq": mapq,
                "identity": identity,
            })

    blocks.sort(key=lambda x: (x["top"], x["top_start"], x["bottom"], x["bottom_start"]))
    return blocks


def merge_nearby_blocks(blocks, merge_gap=100000):
    if not blocks:
        return []

    blocks = sorted(
        blocks,
        key=lambda x: (
            x["top"],
            x["bottom"],
            x["strand"],
            x["top_start"],
            x["bottom_start"],
        ),
    )

    merged = []
    cur = dict(blocks[0])

    for b in blocks[1:]:
        same_pair = (
            b["top"] == cur["top"] and
            b["bottom"] == cur["bottom"] and
            b["strand"] == cur["strand"]
        )

        if not same_pair:
            merged.append(cur)
            cur = dict(b)
            continue

        top_gap = b["top_start"] - cur["top_end"]
        bottom_gap = b["bottom_start"] - cur["bottom_end"]

        if abs(top_gap) <= merge_gap and abs(bottom_gap) <= merge_gap:
            cur["top_start"] = min(cur["top_start"], b["top_start"])
            cur["top_end"] = max(cur["top_end"], b["top_end"])
            cur["bottom_start"] = min(cur["bottom_start"], b["bottom_start"])
            cur["bottom_end"] = max(cur["bottom_end"], b["bottom_end"])
            cur["alnlen"] += b["alnlen"]
            cur["nmatch"] += b["nmatch"]
            cur["identity"] = cur["nmatch"] / cur["alnlen"] if cur["alnlen"] else 0.0
            cur["mapq"] = max(cur["mapq"], b["mapq"])
        else:
            merged.append(cur)
            cur = dict(b)

    merged.append(cur)
    merged.sort(key=lambda x: (x["top"], x["top_start"], x["bottom"], x["bottom_start"]))
    return merged


def write_blocks_tsv(blocks, output_tsv):
    output_tsv = Path(output_tsv)
    with output_tsv.open("w") as out:
        out.write(
            "top_seq\ttop_start\ttop_end\t"
            "bottom_seq\tbottom_start\tbottom_end\t"
            "strand\talnlen\tidentity\tmapq\n"
        )
        for b in blocks:
            out.write(
                f"{b['top']}\t{b['top_start']}\t{b['top_end']}\t"
                f"{b['bottom']}\t{b['bottom_start']}\t{b['bottom_end']}\t"
                f"{b['strand']}\t{b['alnlen']}\t{b['identity']:.4f}\t{b['mapq']}\n"
            )


# ============================================================
# Regions and layout
# ============================================================

def full_regions(records):
    return {
        r["seq_id"]: {
            "start": 0,
            "end": r["length"],
            "length": r["length"],
            "display": r["display"],
        }
        for r in records
    }


def zoom_regions(records, blocks, side, pad_bp=2_000_000):
    out = {}

    for r in records:
        sid = r["seq_id"]
        length = r["length"]

        if side == "top":
            bs = [b for b in blocks if b["top"] == sid]
            starts = [b["top_start"] for b in bs]
            ends = [b["top_end"] for b in bs]
        else:
            bs = [b for b in blocks if b["bottom"] == sid]
            starts = [b["bottom_start"] for b in bs]
            ends = [b["bottom_end"] for b in bs]

        if not bs:
            s, e = 0, length
        else:
            s = max(0, min(starts) - pad_bp)
            e = min(length, max(ends) + pad_bp)
            if e <= s:
                s, e = 0, length

        out[sid] = {
            "start": s,
            "end": e,
            "length": length,
            "display": r["display"],
        }

    return out


def build_axis_layout(records, regions, reversed_ids=None, x0=8, width=84, gap_mb=3.0):
    reversed_ids = reversed_ids or set()
    gap_bp = gap_mb * 1_000_000

    spans = []
    for r in records:
        sid = r["seq_id"]
        span = max(1, regions[sid]["end"] - regions[sid]["start"])
        spans.append(span)

    total = sum(spans) + gap_bp * max(0, len(records) - 1)
    cursor = 0
    layout = {}

    for r, span in zip(records, spans):
        sid = r["seq_id"]
        start_offset = cursor
        end_offset = cursor + span

        x_start = x0 + (start_offset / total) * width
        x_end = x0 + (end_offset / total) * width

        layout[sid] = {
            "x0": x_start,
            "x1": x_end,
            "span": span,
            "offset": start_offset,
            "reversed": sid in reversed_ids,
        }

        cursor += span + gap_bp

    def mapper(seq_id, bp):
        reg = regions[seq_id]
        lay = layout[seq_id]
        s = reg["start"]
        e = reg["end"]

        if e <= s:
            return lay["x0"]

        bp = min(max(bp, s), e)
        frac = (bp - s) / (e - s)

        if lay["reversed"]:
            frac = 1.0 - frac

        return lay["x0"] + frac * (lay["x1"] - lay["x0"])

    return layout, mapper


# ============================================================
# Plotting
# ============================================================

def choose_tick_every(span_bp):
    if span_bp <= 2_000_000:
        return 500_000
    if span_bp <= 10_000_000:
        return 1_000_000
    if span_bp <= 30_000_000:
        return 5_000_000
    if span_bp <= 100_000_000:
        return 20_000_000
    return 50_000_000


def draw_rounded_chr(ax, x0, x1, y, height,
                     facecolor="#F3F4F6",
                     edgecolor="#111827",
                     linewidth=1.15,
                     zorder=10):
    patch = FancyBboxPatch(
        (x0, y - height / 2),
        x1 - x0,
        height,
        boxstyle=f"round,pad=0.003,rounding_size={height / 2}",
        linewidth=linewidth,
        edgecolor=edgecolor,
        facecolor=facecolor,
        zorder=zorder,
    )
    ax.add_patch(patch)
    return patch


def draw_ticks_region(ax, x0, x1, y, start_bp, end_bp,
                      reversed_axis=False,
                      tick_height=0.013,
                      fontsize=6.6,
                      color="#6b7280"):
    span = end_bp - start_bp
    if span <= 0:
        return

    tick_every = choose_tick_every(span)
    first = ((start_bp // tick_every) + 1) * tick_every
    tick = first

    while tick < end_bp:
        frac = (tick - start_bp) / span
        if reversed_axis:
            frac = 1.0 - frac

        x = x0 + frac * (x1 - x0)
        ax.plot([x, x], [y - tick_height, y + tick_height], color=color, lw=0.45, zorder=20)
        ax.text(
            x,
            y - 0.046,
            f"{int(tick / 1e6)}",
            ha="center",
            va="top",
            fontsize=fontsize,
            color=color,
            zorder=20,
        )
        tick += tick_every


def ribbon_patch(x1_top, x2_top, x1_bottom, x2_bottom,
                 y_top, y_bottom,
                 visual_strand="+",
                 color="#8BB8D8",
                 alpha=0.46,
                 zorder=3):
    """
    x coordinates should already be sorted left/right on each chromosome.
    visual_strand is strand after display flipping.
    """
    ctrl = abs(y_top - y_bottom) * 0.58

    if visual_strand == "+":
        verts = [
            (x1_top, y_top),
            (x2_top, y_top),
            (x2_top, y_top - ctrl),
            (x2_bottom, y_bottom + ctrl),
            (x2_bottom, y_bottom),
            (x1_bottom, y_bottom),
            (x1_bottom, y_bottom + ctrl),
            (x1_top, y_top - ctrl),
            (x1_top, y_top),
            (0, 0),
        ]
    else:
        verts = [
            (x1_top, y_top),
            (x2_top, y_top),
            (x2_top, y_top - ctrl),
            (x1_bottom, y_bottom + ctrl),
            (x1_bottom, y_bottom),
            (x2_bottom, y_bottom),
            (x2_bottom, y_bottom + ctrl),
            (x1_top, y_top - ctrl),
            (x1_top, y_top),
            (0, 0),
        ]

    codes = [
        MplPath.MOVETO,
        MplPath.LINETO,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.LINETO,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CURVE4,
        MplPath.CLOSEPOLY,
    ]

    return PathPatch(
        MplPath(verts, codes),
        facecolor=color,
        edgecolor="none",
        alpha=alpha,
        zorder=zorder,
    )


def plot_synteny(blocks,
                 top_records,
                 bottom_records,
                 output_prefix,
                 mode="zoom",
                 pad_bp=2_000_000,
                 gap_mb=3.0,
                 fig_width=18.0,
                 fig_height=8.2,
                 title="Chromosome synteny",
                 top_group_label="Top group",
                 bottom_group_label="Bottom group",
                 reversed_top_ids=None,
                 reversed_bottom_ids=None,
                 transparent=False):

    reversed_top_ids = reversed_top_ids or set()
    reversed_bottom_ids = reversed_bottom_ids or set()

    if mode == "full":
        top_regions = full_regions(top_records)
        bottom_regions = full_regions(bottom_records)
        mode_text = "Full-scale chromosome view"
    else:
        top_regions = zoom_regions(top_records, blocks, side="top", pad_bp=pad_bp)
        bottom_regions = zoom_regions(bottom_records, blocks, side="bottom", pad_bp=pad_bp)
        mode_text = "Zoomed to aligned regions"

    top_layout, tx = build_axis_layout(
        top_records,
        top_regions,
        reversed_ids=reversed_top_ids,
        x0=8,
        width=84,
        gap_mb=gap_mb,
    )
    bottom_layout, bx = build_axis_layout(
        bottom_records,
        bottom_regions,
        reversed_ids=reversed_bottom_ids,
        x0=8,
        width=84,
        gap_mb=gap_mb,
    )

    plt.rcParams["font.family"] = "DejaVu Sans"
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["ps.fonttype"] = 42
    plt.rcParams["svg.fonttype"] = "none"

    fig, ax = create_figure(fig_width, fig_height)
    ax.set_xlim(0, 100)
    ax.set_ylim(-0.14, 1.08)
    ax.axis("off")

    forward_color = "#8BB8D8"
    reverse_color = "#D99A8B"
    chr_face = "#F3F4F6"
    chr_edge = "#111827"
    text_dark = "#111827"
    text_mid = "#4B5563"

    y_top = 0.80
    y_bottom = 0.22
    bar_h = 0.043

    if not transparent:
        ax.add_patch(
            FancyBboxPatch(
                (2.1, -0.06),
                95.8,
                1.08,
                boxstyle="round,pad=0.015,rounding_size=0.025",
                facecolor="#fbfbfd",
                edgecolor="#e5e7eb",
                lw=0.8,
                zorder=0,
            )
        )

    # Draw long ribbons first; shorter ribbons on top.
    plot_blocks = sorted(blocks, key=lambda b: b["alnlen"], reverse=True)

    for b in plot_blocks:
        top_is_rev = b["top"] in reversed_top_ids
        bottom_is_rev = b["bottom"] in reversed_bottom_ids

        visual_strand = b["strand"]
        if top_is_rev ^ bottom_is_rev:
            visual_strand = invert_strand(visual_strand)

        color = forward_color if visual_strand == "+" else reverse_color
        alpha = 0.42 if visual_strand == "+" else 0.50

        xt1 = tx(b["top"], b["top_start"])
        xt2 = tx(b["top"], b["top_end"])
        xb1 = bx(b["bottom"], b["bottom_start"])
        xb2 = bx(b["bottom"], b["bottom_end"])

        xt_left, xt_right = sorted([xt1, xt2])
        xb_left, xb_right = sorted([xb1, xb2])

        p = ribbon_patch(
            xt_left,
            xt_right,
            xb_left,
            xb_right,
            y_top - bar_h / 2,
            y_bottom + bar_h / 2,
            visual_strand=visual_strand,
            color=color,
            alpha=alpha,
            zorder=2 if visual_strand == "+" else 3,
        )
        ax.add_patch(p)

    # Top chromosomes
    for r in top_records:
        sid = r["seq_id"]
        reg = top_regions[sid]
        lay = top_layout[sid]
        is_rev = sid in reversed_top_ids

        draw_rounded_chr(
            ax,
            lay["x0"],
            lay["x1"],
            y_top,
            bar_h,
            facecolor=chr_face,
            edgecolor=chr_edge,
            linewidth=1.20,
            zorder=10,
        )

        flip_tag = "  ← flipped" if is_rev else ""
        shown_span = reg["end"] - reg["start"]
        label = (
            f"{reg['display']}{flip_tag}\n"
            f"{fmt_bp(reg['start'])}-{fmt_bp(reg['end'])}\n"
            f"span {fmt_bp(shown_span)}"
        )

        ax.text(
            (lay["x0"] + lay["x1"]) / 2,
            y_top + 0.078,
            label,
            ha="center",
            va="bottom",
            fontsize=8.4,
            color=text_dark,
            linespacing=1.22,
        )

        draw_ticks_region(
            ax,
            lay["x0"],
            lay["x1"],
            y_top,
            reg["start"],
            reg["end"],
            reversed_axis=is_rev,
        )

    ax.text(
        6.5,
        y_top,
        top_group_label,
        ha="right",
        va="center",
        fontsize=12.5,
        color=text_dark,
        fontweight="bold",
    )

    # Bottom chromosomes
    for r in bottom_records:
        sid = r["seq_id"]
        reg = bottom_regions[sid]
        lay = bottom_layout[sid]
        is_rev = sid in reversed_bottom_ids

        draw_rounded_chr(
            ax,
            lay["x0"],
            lay["x1"],
            y_bottom,
            bar_h,
            facecolor=chr_face,
            edgecolor=chr_edge,
            linewidth=1.20,
            zorder=10,
        )

        flip_tag = "  ← flipped" if is_rev else ""
        shown_span = reg["end"] - reg["start"]
        label = (
            f"{reg['display']}{flip_tag}\n"
            f"{fmt_bp(reg['start'])}-{fmt_bp(reg['end'])}\n"
            f"span {fmt_bp(shown_span)}"
        )

        ax.text(
            (lay["x0"] + lay["x1"]) / 2,
            y_bottom - 0.088,
            label,
            ha="center",
            va="top",
            fontsize=8.4,
            color=text_dark,
            linespacing=1.25,
        )

        draw_ticks_region(
            ax,
            lay["x0"],
            lay["x1"],
            y_bottom,
            reg["start"],
            reg["end"],
            reversed_axis=is_rev,
        )

    ax.text(
        6.5,
        y_bottom,
        bottom_group_label,
        ha="right",
        va="center",
        fontsize=12.5,
        color=text_dark,
        fontweight="bold",
    )

    total_aln = sum(b["alnlen"] for b in blocks)
    n_forward = 0
    n_reverse = 0

    for b in blocks:
        v = b["strand"]
        if (b["top"] in reversed_top_ids) ^ (b["bottom"] in reversed_bottom_ids):
            v = invert_strand(v)
        if v == "+":
            n_forward += 1
        else:
            n_reverse += 1

    ax.text(
        50,
        1.045,
        title,
        ha="center",
        va="top",
        fontsize=15.5,
        color=text_dark,
        fontweight="bold",
    )

    flip_info = ""
    if reversed_top_ids or reversed_bottom_ids:
        flip_info = f"  |  flipped: top={len(reversed_top_ids)}, bottom={len(reversed_bottom_ids)}"

    ax.text(
        50,
        0.995,
        f"{mode_text}  |  blocks: {len(blocks)}  |  aligned length: {fmt_bp(total_aln)}  |  visual +: {n_forward}, visual -: {n_reverse}{flip_info}",
        ha="center",
        va="top",
        fontsize=9.8,
        color=text_mid,
    )

    legend_elements = [
        Line2D([0], [0], color=forward_color, lw=8, alpha=0.68, label="Forward synteny in displayed orientation"),
        Line2D([0], [0], color=reverse_color, lw=8, alpha=0.75, label="Reverse / inversion-like in displayed orientation"),
    ]

    ax.legend(
        handles=legend_elements,
        loc="lower center",
        bbox_to_anchor=(0.5, -0.095),
        ncol=2,
        frameon=False,
        fontsize=10.2,
    )

    output_prefix = Path(output_prefix)
    fig.savefig(f"{output_prefix}.{mode}.pdf", pad_inches=0.30, transparent=transparent)
    fig.savefig(f"{output_prefix}.{mode}.svg", pad_inches=0.30, transparent=transparent)
    fig.savefig(f"{output_prefix}.{mode}.png", dpi=450, pad_inches=0.30, transparent=transparent)
    plt.close(fig)


# ============================================================
# Whole-genome split mode
# ============================================================

def filter_records_by_length(records, min_chr_len):
    return [r for r in records if r["length"] >= min_chr_len]


def choose_bottom_records_for_top(top_id, blocks, bottom_record_dict,
                                  min_pair_aln=1_000_000,
                                  max_bottom_per_top=5):
    aln_sum = defaultdict(int)
    for b in blocks:
        if b["top"] == top_id:
            aln_sum[b["bottom"]] += b["alnlen"]

    candidates = [
        (bottom_id, aln)
        for bottom_id, aln in aln_sum.items()
        if aln >= min_pair_aln and bottom_id in bottom_record_dict
    ]
    candidates.sort(key=lambda x: x[1], reverse=True)

    selected = [bottom_record_dict[x[0]] for x in candidates[:max_bottom_per_top]]
    return selected, candidates


def run_one_whole_genome_plot(task):
    (
        top_record,
        selected_bottom_records,
        blocks,
        outdir,
        prefix,
        modes,
        pad_bp,
        gap_mb,
        fig_width,
        fig_height,
        top_label,
        bottom_label,
        title_prefix,
        transparent,
        no_merge,
        merge_gap,
        reversed_top_ids,
        reversed_bottom_ids,
    ) = task

    top_id = top_record["seq_id"]
    bottom_ids = {r["seq_id"] for r in selected_bottom_records}

    sub_blocks = [b for b in blocks if b["top"] == top_id and b["bottom"] in bottom_ids]
    if not sub_blocks:
        return f"[skip] {top_id}: no blocks"

    if not no_merge:
        sub_blocks = merge_nearby_blocks(sub_blocks, merge_gap=merge_gap)

    sub_reversed_top_ids = {top_id} if top_id in reversed_top_ids else set()
    sub_reversed_bottom_ids = {r["seq_id"] for r in selected_bottom_records if r["seq_id"] in reversed_bottom_ids}

    out_prefix = Path(outdir) / f"{prefix}.{safe_name(top_id)}"
    figure_title = f"{title_prefix} | {top_record['display']}" if title_prefix else f"{top_record['display']} synteny"

    for mode in modes:
        plot_synteny(
            blocks=sub_blocks,
            top_records=[top_record],
            bottom_records=selected_bottom_records,
            output_prefix=out_prefix,
            mode=mode,
            pad_bp=pad_bp,
            gap_mb=gap_mb,
            fig_width=fig_width,
            fig_height=fig_height,
            title=figure_title,
            top_group_label=top_label,
            bottom_group_label=bottom_label,
            reversed_top_ids=sub_reversed_top_ids,
            reversed_bottom_ids=sub_reversed_bottom_ids,
            transparent=transparent,
        )
        write_blocks_tsv(sub_blocks, f"{out_prefix}.{mode}.blocks.tsv")

    flip_msg = ""
    if sub_reversed_top_ids or sub_reversed_bottom_ids:
        flip_msg = f" flipped_top={','.join(sorted(sub_reversed_top_ids)) or 'none'} flipped_bottom={','.join(sorted(sub_reversed_bottom_ids)) or 'none'}"

    return (
        f"[done] {top_id}: bottom={','.join(r['seq_id'] for r in selected_bottom_records)} "
        f"blocks={len(sub_blocks)}{flip_msg}"
    )


def whole_genome_mode(args):
    if not args.top_genome or not args.bottom_genome:
        raise ValueError("--whole-genome requires --top-genome and --bottom-genome")

    outdir = Path(args.outdir).expanduser().resolve() if args.outdir else Path.cwd() / "whole_genome_synteny"
    outdir.mkdir(parents=True, exist_ok=True)

    prefix = safe_name(args.prefix) if args.prefix else "whole_genome_synteny"

    top_genome = Path(args.top_genome).expanduser().resolve()
    bottom_genome = Path(args.bottom_genome).expanduser().resolve()

    if not top_genome.exists():
        raise FileNotFoundError(f"--top-genome not found: {top_genome}")
    if not bottom_genome.exists():
        raise FileNotFoundError(f"--bottom-genome not found: {bottom_genome}")

    top_records_all = read_fasta_records([top_genome], input_names=[top_genome.name], label_source="header")
    bottom_records_all = read_fasta_records([bottom_genome], input_names=[bottom_genome.name], label_source="header")

    top_records = filter_records_by_length(top_records_all, args.min_chr_len)
    bottom_records = filter_records_by_length(bottom_records_all, args.min_chr_len)

    if not top_records:
        raise RuntimeError("No top chromosome/contig passed --min-chr-len")
    if not bottom_records:
        raise RuntimeError("No bottom chromosome/contig passed --min-chr-len")

    turn_top_names, turn_bottom_names = parse_turn_spec(args.turn)
    reversed_top_ids = match_turn_records(top_records, turn_top_names, "whole-genome top")
    reversed_bottom_ids = match_turn_records(bottom_records, turn_bottom_names, "whole-genome bottom")

    print(f"[whole-genome] top records kept: {len(top_records)} / {len(top_records_all)}", file=sys.stderr)
    print(f"[whole-genome] bottom records kept: {len(bottom_records)} / {len(bottom_records_all)}", file=sys.stderr)
    print(f"[whole-genome] --turn: {args.turn if args.turn else 'none'}", file=sys.stderr)
    print(f"[whole-genome] top flipped: {','.join(sorted(reversed_top_ids)) if reversed_top_ids else 'none'}", file=sys.stderr)
    print(f"[whole-genome] bottom flipped: {','.join(sorted(reversed_bottom_ids)) if reversed_bottom_ids else 'none'}", file=sys.stderr)

    paf_file = outdir / f"{prefix}.whole_genome.paf"

    run_minimap2(
        target_fa=top_genome,
        query_fa=bottom_genome,
        paf_out=paf_file,
        minimap2=args.minimap2,
        threads=args.threads,
        preset=args.preset,
        force=args.force,
    )

    top_seq_ids = [r["seq_id"] for r in top_records]
    bottom_seq_ids = [r["seq_id"] for r in bottom_records]

    raw_blocks = parse_paf(
        paf_file=paf_file,
        top_seq_ids=top_seq_ids,
        bottom_seq_ids=bottom_seq_ids,
        min_block=args.min_block,
        min_mapq=args.min_mapq,
        min_identity=args.min_identity,
    )

    raw_tsv = outdir / f"{prefix}.whole_genome.raw_blocks.tsv"
    write_blocks_tsv(raw_blocks, raw_tsv)

    if not raw_blocks:
        raise RuntimeError(
            "No whole-genome blocks passed filters. Try:\n"
            "  --preset asm10\n"
            "  --min-block 5000\n"
            "  --min-identity 0.65\n"
            "  --min-mapq 0\n"
            "  --force"
        )

    bottom_record_dict = {r["seq_id"]: r for r in bottom_records}
    modes = ["zoom", "full"] if args.mode == "both" else [args.mode]

    tasks = []
    pairing_tsv = outdir / f"{prefix}.whole_genome.auto_pairs.tsv"

    with pairing_tsv.open("w") as out:
        out.write("top_seq\ttop_len\tselected_bottom_seqs\tselected_bottom_aln_lengths\n")

        for top_record in top_records:
            selected_bottom_records, candidates = choose_bottom_records_for_top(
                top_id=top_record["seq_id"],
                blocks=raw_blocks,
                bottom_record_dict=bottom_record_dict,
                min_pair_aln=args.min_pair_aln,
                max_bottom_per_top=args.max_bottom_per_top,
            )

            if not selected_bottom_records:
                print(f"[skip] {top_record['seq_id']}: no bottom seq passed --min-pair-aln", file=sys.stderr)
                continue

            selected_ids = [r["seq_id"] for r in selected_bottom_records]
            selected_alns = [str(aln) for _bottom_id, aln in candidates[:args.max_bottom_per_top]]

            out.write(
                f"{top_record['seq_id']}\t{top_record['length']}\t"
                f"{','.join(selected_ids)}\t{','.join(selected_alns)}\n"
            )

            tasks.append((
                top_record,
                selected_bottom_records,
                raw_blocks,
                outdir,
                prefix,
                modes,
                int(args.pad_mb * 1_000_000),
                args.gap_mb,
                args.fig_width,
                args.fig_height,
                args.top_label,
                args.bottom_label,
                args.title,
                args.transparent,
                args.no_merge,
                args.merge_gap,
                reversed_top_ids,
                reversed_bottom_ids,
            ))

    if not tasks:
        raise RuntimeError("No plotting tasks generated. Lower --min-pair-aln or --min-chr-len.")

    print(f"[whole-genome] plotting tasks: {len(tasks)}", file=sys.stderr)
    print(f"[whole-genome] plot workers: {args.plot_workers}", file=sys.stderr)

    if args.plot_workers <= 1:
        for task in tasks:
            msg = run_one_whole_genome_plot(task)
            print(msg, file=sys.stderr)
    else:
        with Pool(processes=args.plot_workers) as pool:
            for msg in pool.imap_unordered(run_one_whole_genome_plot, tasks):
                print(msg, file=sys.stderr)

    print("[done whole-genome]", file=sys.stderr)
    print(f"Output directory: {outdir}", file=sys.stderr)
    print(f"PAF: {paf_file}", file=sys.stderr)
    print(f"Raw blocks: {raw_tsv}", file=sys.stderr)
    print(f"Auto pairs: {pairing_tsv}", file=sys.stderr)


# ============================================================
# Seqid mode
# ============================================================

def seqid_mode(args):
    top_names, bottom_names, top_dir, bottom_dir, reverse_spec = parse_seqid_file(args.seqid)
    turn_top_names, turn_bottom_names = parse_turn_spec(reverse_spec)

    top_fastas = [resolve_fasta_path(x, top_dir) for x in top_names]
    bottom_fastas = [resolve_fasta_path(x, bottom_dir) for x in bottom_names]

    outdir = Path(args.outdir).expanduser().resolve() if args.outdir else Path.cwd() / "synteny_plot_from_seqid"
    outdir.mkdir(parents=True, exist_ok=True)

    prefix = safe_name(args.prefix) if args.prefix else safe_prefix_from_seqid(top_names, bottom_names)

    top_records = read_fasta_records(top_fastas, input_names=top_names, label_source=args.label_source)
    bottom_records = read_fasta_records(bottom_fastas, input_names=bottom_names, label_source=args.label_source)

    reversed_top_ids = match_turn_records(top_records, turn_top_names, "seqid top")
    reversed_bottom_ids = match_turn_records(bottom_records, turn_bottom_names, "seqid bottom")

    print("[seqid]", args.seqid, file=sys.stderr)
    print("[seqid line5 turn]", reverse_spec if reverse_spec else "none", file=sys.stderr)

    print("[top files]", file=sys.stderr)
    for p in top_fastas:
        print(f"  {p}", file=sys.stderr)

    print("[bottom files]", file=sys.stderr)
    for p in bottom_fastas:
        print(f"  {p}", file=sys.stderr)

    print("[top records]", file=sys.stderr)
    for r in top_records:
        tag = " [flipped]" if r["seq_id"] in reversed_top_ids else ""
        print(f"  {r['seq_id']} | {r['display']} | {fmt_bp(r['length'])}{tag}", file=sys.stderr)

    print("[bottom records]", file=sys.stderr)
    for r in bottom_records:
        tag = " [flipped]" if r["seq_id"] in reversed_bottom_ids else ""
        print(f"  {r['seq_id']} | {r['display']} | {fmt_bp(r['length'])}{tag}", file=sys.stderr)

    top_merged_fa = outdir / f"{prefix}.top.merged.fa"
    bottom_merged_fa = outdir / f"{prefix}.bottom.merged.fa"
    paf_file = outdir / f"{prefix}.paf"

    raw_blocks_tsv = outdir / f"{prefix}.raw_blocks.tsv"
    final_blocks_tsv = outdir / f"{prefix}.plot_blocks.tsv"

    merge_fastas(top_fastas, top_merged_fa)
    merge_fastas(bottom_fastas, bottom_merged_fa)

    run_minimap2(
        target_fa=top_merged_fa,
        query_fa=bottom_merged_fa,
        paf_out=paf_file,
        minimap2=args.minimap2,
        threads=args.threads,
        preset=args.preset,
        force=args.force,
    )

    top_seq_ids = [r["seq_id"] for r in top_records]
    bottom_seq_ids = [r["seq_id"] for r in bottom_records]

    raw_blocks = parse_paf(
        paf_file=paf_file,
        top_seq_ids=top_seq_ids,
        bottom_seq_ids=bottom_seq_ids,
        min_block=args.min_block,
        min_mapq=args.min_mapq,
        min_identity=args.min_identity,
    )

    write_blocks_tsv(raw_blocks, raw_blocks_tsv)
    print(f"[blocks] raw filtered blocks: {len(raw_blocks)}", file=sys.stderr)

    if args.no_merge:
        final_blocks = raw_blocks
    else:
        final_blocks = merge_nearby_blocks(raw_blocks, merge_gap=args.merge_gap)

    write_blocks_tsv(final_blocks, final_blocks_tsv)
    print(f"[blocks] plotted blocks: {len(final_blocks)}", file=sys.stderr)

    if not final_blocks:
        raise RuntimeError(
            "No blocks passed filters. Try:\n"
            "  --preset asm10\n"
            "  --min-block 5000\n"
            "  --min-mapq 0\n"
            "  --min-identity 0.65\n"
            "  --force"
        )

    output_prefix = outdir / prefix
    modes = ["zoom", "full"] if args.mode == "both" else [args.mode]

    for mode in modes:
        plot_synteny(
            blocks=final_blocks,
            top_records=top_records,
            bottom_records=bottom_records,
            output_prefix=output_prefix,
            mode=mode,
            pad_bp=int(args.pad_mb * 1_000_000),
            gap_mb=args.gap_mb,
            fig_width=args.fig_width,
            fig_height=args.fig_height,
            title=args.title,
            top_group_label=args.top_label,
            bottom_group_label=args.bottom_label,
            reversed_top_ids=reversed_top_ids,
            reversed_bottom_ids=reversed_bottom_ids,
            transparent=args.transparent,
        )

    print("[done seqid]", file=sys.stderr)
    print(f"Output directory: {outdir}", file=sys.stderr)
    print(f"PAF: {paf_file}", file=sys.stderr)
    print(f"Raw blocks: {raw_blocks_tsv}", file=sys.stderr)
    print(f"Plot blocks: {final_blocks_tsv}", file=sys.stderr)

    for mode in modes:
        print(f"PDF: {output_prefix}.{mode}.pdf", file=sys.stderr)
        print(f"SVG: {output_prefix}.{mode}.svg", file=sys.stderr)
        print(f"PNG: {output_prefix}.{mode}.png", file=sys.stderr)


# ============================================================
# Main
# ============================================================

def main():
    parser = argparse.ArgumentParser(
        description="Draw chromosome synteny from seqid config or whole-genome split mode."
    )

    # Mode control
    parser.add_argument(
        "--whole-genome",
        action="store_true",
        help="Enable whole-genome split plotting mode. If not set, use seqid mode."
    )

    # Seqid mode
    parser.add_argument(
        "-s",
        "--seqid",
        default=None,
        help="4/5-line seqid config file. Required unless --whole-genome is used."
    )

    # Whole-genome mode
    parser.add_argument(
        "--top-genome",
        default=None,
        help="Top/reference genome FASTA for --whole-genome mode."
    )
    parser.add_argument(
        "--bottom-genome",
        default=None,
        help="Bottom/query genome FASTA for --whole-genome mode."
    )
    parser.add_argument(
        "--plot-workers",
        type=int,
        default=4,
        help="Parallel plotting workers for --whole-genome mode. Default: 4."
    )
    parser.add_argument(
        "--min-chr-len",
        type=int,
        default=5_000_000,
        help="Whole-genome mode: keep chromosomes/contigs >= this length. Default: 5 Mb."
    )
    parser.add_argument(
        "--min-pair-aln",
        type=int,
        default=1_000_000,
        help="Whole-genome mode: minimum total aligned bp for a top-bottom chromosome pair. Default: 1 Mb."
    )
    parser.add_argument(
        "--max-bottom-per-top",
        type=int,
        default=5,
        help="Whole-genome mode: max bottom chromosomes drawn for each top chromosome. Default: 5."
    )
    parser.add_argument(
        "--turn",
        default="",
        help=(
            "Whole-genome mode: flip selected chromosomes in the plot only. "
            "Default unlabelled names refer to top genome, e.g. --turn chr1,chr2. "
            "Use --turn 'top:chr1,chr2;bottom:chr3' to specify groups."
        )
    )

    # Output and labels
    parser.add_argument("-o", "--outdir", default=None, help="Output directory.")
    parser.add_argument("--prefix", default=None, help="Output prefix.")
    parser.add_argument("--top-label", default="Top group", help="Left label for upper group.")
    parser.add_argument("--bottom-label", default="Bottom group", help="Left label for lower group.")
    parser.add_argument("--title", default="Chromosome synteny", help="Figure title.")

    parser.add_argument(
        "--label-source",
        choices=["file", "header"],
        default="file",
        help="Seqid mode: use file stem or FASTA header as displayed label. Default: file. Whole-genome mode uses header."
    )

    parser.add_argument(
        "--mode",
        choices=["zoom", "full", "both"],
        default="zoom",
        help="zoom: aligned regions only; full: full chromosome lengths; both: output both."
    )

    # Plotting
    parser.add_argument("--pad-mb", type=float, default=1.0, help="Padding around aligned region in zoom mode. Default: 1 Mb.")
    parser.add_argument("--gap-mb", type=float, default=4.0, help="Visual gap between chromosomes in same group. Default: 4 Mb.")
    parser.add_argument("--fig-width", type=float, default=18.0, help="Figure width in inches. Default: 18.")
    parser.add_argument("--fig-height", type=float, default=8.2, help="Figure height in inches. Default: 8.2.")
    parser.add_argument("--transparent", action="store_true", help="Export transparent background.")

    # Minimap2 and filtering
    parser.add_argument("--threads", type=int, default=16, help="minimap2 threads. Default: 16.")
    parser.add_argument("--minimap2", default="minimap2", help="minimap2 executable path. Default: minimap2 in PATH.")
    parser.add_argument("--preset", choices=["asm5", "asm10", "asm20"], default="asm5", help="minimap2 assembly preset. Default: asm5.")
    parser.add_argument("--min-block", type=int, default=20000, help="Minimum alignment block length to keep. Default: 20000 bp.")
    parser.add_argument("--min-mapq", type=int, default=0, help="Minimum PAF MAPQ. Default: 0.")
    parser.add_argument("--min-identity", type=float, default=0.70, help="Minimum identity = nmatch/alnlen. Default: 0.70.")
    parser.add_argument("--merge-gap", type=int, default=300000, help="Merge nearby collinear blocks with gap <= this value. Default: 300000 bp.")
    parser.add_argument("--no-merge", action="store_true", help="Do not merge nearby blocks.")
    parser.add_argument("--force", action="store_true", help="Force rerun minimap2 even if PAF exists.")

    args = parser.parse_args()

    if args.whole_genome:
        whole_genome_mode(args)
    else:
        if not args.seqid:
            raise ValueError("Default mode requires -s/--seqid. Use --whole-genome for genome-wide split plotting.")
        seqid_mode(args)


if __name__ == "__main__":
    main()
