"""Realign specified windows without changing the input FASTA or the genome-wide PAF."""
import hashlib
import json
import os
import shutil
import subprocess
from pathlib import Path

from .native_fasta import fresh_indexes, indexed_window


def relative(path, directory):
    return os.path.relpath(Path(path).resolve(), Path(directory).resolve())


def _window(row, base, samtools, indexes=None):
    seqid, chrom, start, end = (row[k] for k in ("id", "chrom", "start", "end"))
    if not isinstance(seqid, str) or not seqid or any(c.isspace() or c == ">" for c in seqid):
        raise ValueError("Local FASTA row id must be a nonempty token")
    if type(start) is not int or type(end) is not int or not 0 <= start < end:
        raise ValueError(f"{seqid}: expected a positive 0-based half-open window")
    if bool(row.get("fasta")) == bool(row.get("window_fasta")):
        raise ValueError(f"{seqid}: supply one of fasta (genome) or window_fasta (extracted window)")
    if row.get("fasta"):
        sequence = indexed_window(base / row["fasta"], chrom, start, end, samtools, indexes).upper()
    else:
        lines = (base / row["window_fasta"]).read_bytes().splitlines()
        header, body = (lines[0], lines[1:]) if lines else (b"", [])
        if not header.startswith(b">") or header[1:].split(None,1)[:1] != [seqid.encode()]:
            raise ValueError(f"{seqid}: FASTA header does not identify the requested window")
        if any(line.startswith(b">") for line in body):
            raise ValueError(f"{seqid}: window FASTA contains multiple records")
        sequence = b"".join(body).upper()
    if len(sequence) != end-start or not set(sequence).issubset(b"ACGTRYSWKMBDHVN"):
        raise ValueError(f"{seqid}: window is truncated, incorrectly sized, or contains non-DNA characters")
    return sequence


def align_windows(manifest_path, work, binary="minimap2", samtools="samtools", threads=1,
                  secondary=False, preset="asm20"):
    path, work = Path(manifest_path).resolve(), Path(work).resolve()
    if threads < 1 or preset not in {"asm5", "asm10", "asm20"}:
        raise ValueError("Invalid thread count or alignment preset")
    exe = shutil.which(binary)
    if not exe:
        raise ValueError(f"Cannot find minimap2: {binary}")
    version = subprocess.check_output([exe,"--version"],text=True).strip()
    doc = json.loads(path.read_text(encoding="utf-8"))
    rows = doc.get("rows", [])
    if len(rows)<2 or len({r["id"] for r in rows})!=len(rows):
        raise ValueError("At least two rows with distinct ids are required")
    if work.exists():
        raise ValueError(f"Choose a fresh alignment directory, already exists: {work}")
    adjacent={(a["id"],b["id"]) for a,b in zip(rows,rows[1:])}
    skipped={}
    seen=set()
    for spec in doc.get("pairs",[]):
        key=spec["upper"],spec["lower"]
        if key not in adjacent or key in seen:
            raise ValueError(f"Unexpected or duplicate pair in FASTA manifest: {key}")
        seen.add(key)
        if type(spec.get("skip",False)) is not bool:
            raise ValueError(f"{key}: skip must be a JSON boolean")
        if spec.get("skip") is True:
            if "paf" in spec or any((e["upper"],e["lower"])==key for e in doc.get("events",[])):
                raise ValueError("A skipped pair cannot contain PAF or external event evidence")
            skipped[key]=spec
    work.mkdir(parents=True)
    doc["pairs"] = []
    report = {"aligner":"minimap2","version":version,"preset":preset,"secondary":secondary,
              "threads":threads,"inputs":[],"commands":[]}
    fastas=[]
    native_paths = [path.parent / r["fasta"] for r in rows if r.get("fasta")]
    with fresh_indexes(native_paths, samtools, work) as indexes:
        for i,row in enumerate(rows):
            seq=_window(row,path.parent,samtools,indexes)
            name=f"row_{i+1:02}.fa"
            with (work/name).open("wb") as handle:
                handle.write((">"+row["id"]+"\n").encode())
                for j in range(0,len(seq),80):
                    handle.write(seq[j:j+80]+b"\n")
            report["inputs"].append({"id":row["id"],"chrom":row["chrom"],"start":row["start"],"end":row["end"],
                                     "sequence_sha256":hashlib.sha256(seq).hexdigest()})
            row.pop("fasta",None)
            row["window_fasta"]=name
            fastas.append(name)
    for i,(t,q) in enumerate(zip(fastas,fastas[1:])):
        key=rows[i]["id"],rows[i+1]["id"]
        if key in skipped:
            doc["pairs"].append(skipped[key])
            continue
        prefix=f"pair_{i+1:02}"
        args=[exe,"-x",preset,"-c","--eqx","--secondary="+("yes" if secondary else "no"),
              "-t",str(threads),t,q]
        with (work/(prefix+".paf")).open("wb") as out, (work/(prefix+".log")).open("wb") as err:
            subprocess.run(args,stdout=out,stderr=err,check=True,cwd=work)
        report["commands"].append({"argv":args,"paf":prefix+".paf","stderr":prefix+".log"})
        doc["pairs"].append({"upper":rows[i]["id"],"lower":rows[i+1]["id"],"paf":prefix+".paf","space":"window"})
    for key in ("tracks","events"):
        for rec in doc.get(key,[]):
            rec["path"]=relative(path.parent/rec["path"],work)
    final=work/"aligned.json"
    final.write_text(json.dumps(doc,indent=2)+"\n",encoding="utf-8")
    (work/"run.json").write_text(json.dumps(report,indent=2)+"\n",encoding="utf-8")
    return final
