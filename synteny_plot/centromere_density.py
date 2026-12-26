"""TRF-density candidate inference with an explicit legacy-method comparison.

Adapted from the user's prepare_species_centromere.py: 100 kb bins, a 500 kb
seed, then extension at 30% repeat coverage. The default counts union bases,
never labels an unsupported chromosome, and reports ties while selecting the first.
These intervals are repeat-enrichment candidates, not functional centromeres.
"""

import argparse
from array import array
from concurrent.futures import ProcessPoolExecutor
import csv
import hashlib
import json
import math
import re
from pathlib import Path

from .repeat_annotations import iter_repeat_features, normalise_chunk_feature

_END_MOTIFS={s[i:]+s[:i] for s in ("TTAGGG","CCCTAA") for i in range(6)}


def characterize(intervals,periods,end_motifs,start,end):
    groups={};short=[];terminal=[];all_spans=[]
    for (a,b),period,flag in zip(intervals,periods,end_motifs):
        a,b=max(a,start),min(b,end)
        if a>=b:continue
        groups.setdefault(period,[]).append((a,b));all_spans.append((a,b))
        if 0<period<=10:short.append((a,b))
        if flag:terminal.append((a,b))
    total=lambda spans:sum(b-a for a,b in union_intervals(spans))
    union=total(all_spans)
    return dict(unionBp=union,shortPeriodMaxBp=10,shortPeriodUnionBp=total(short),
        canonicalTTAGGGUnionBp=total(terminal),
        periodGroups=sorted([dict(periodBp=p,unionBp=total(spans),records=len(spans)) for p,spans in groups.items()],key=lambda x:-x['unionBp']),
        interpretation="Period classes may overlap; TTAGGG motif matching is sequence annotation, not functional centromere evidence")


def union_intervals(intervals):
    result = []
    for a, b in sorted(intervals):
        if result and a <= result[-1][1]:
            result[-1] = (result[-1][0], max(result[-1][1], b))
        else:
            result.append((a, b))
    return result


def coverage_bins(intervals, length, bin_size):
    cov = [0] * math.ceil(length / bin_size)
    for a, b in intervals:
        if not 0 <= a < b <= length:
            raise ValueError("Interval outside native chromosome")
        for i in range(a // bin_size, (b - 1) // bin_size + 1):
            cov[i] += min(b, (i+1)*bin_size) - max(a, i*bin_size)
    return cov


def infer_peak(cov, length, bin_size, seed_window, extend_fraction, legacy=False):
    n = len(cov)
    if not n or (not any(cov) and not legacy):
        return None
    width = max(1, seed_window // bin_size)
    if legacy and width > n:
        # numpy.convolve(mode='valid') on a short chromosome can place its seed
        # outside that chromosome. Do not reproduce invalid genomic intervals.
        return None
    width = min(width, n)
    prefix = [0]
    for v in cov:
        prefix.append(prefix[-1]+v)
    scores = [prefix[i+width]-prefix[i] for i in range(n-width+1)]
    support = max(scores)
    seed = scores.index(support)
    left, right = seed, seed+width

    def density(i):
        denominator = bin_size if legacy else min(bin_size, length-i*bin_size)
        return cov[i]/denominator

    while left > 0 and density(left-1) >= extend_fraction:
        left -= 1
    while right < n and density(right) >= extend_fraction:
        right += 1
    start, end = left*bin_size, min(length, right*bin_size)
    return dict(start=start, end=end, supportBp=prefix[right]-prefix[left],
                density=(prefix[right]-prefix[left])/(end-start),
                seedStart=seed*bin_size, seedEnd=min(length,(seed+width)*bin_size),
                seedSupportBp=support, tiedSeedWindows=scores.count(support),
                selection="first maximal rolling support; ties retained in count",
                supported=support>0)


def compare_intervals(candidate, references):
    result = []
    for r in references:
        overlap = max(0,min(candidate["end"],r["end"])-max(candidate["start"],r["start"]))
        a, b = candidate["end"]-candidate["start"], r["end"]-r["start"]
        result.append(dict(referenceId=r.get("id"),referenceStart=r["start"],referenceEnd=r["end"],
                           overlapBp=overlap, candidateOverlapFraction=overlap/a,
                           referenceOverlapFraction=overlap/b, intersectionOverUnion=overlap/(a+b-overlap),
                           midpointDistanceBp=abs(candidate["start"]+candidate["end"]-r["start"]-r["end"])/2))
    return sorted(result,key=lambda r:(-r["intersectionOverUnion"],r["midpointDistanceBp"]))


def sha256(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as handle:
        for chunk in iter(lambda:handle.read(8*1024*1024), b""):
            h.update(chunk)
    return h.hexdigest()


def write_tsv(path, rows, fields):
    with Path(path).open("w",newline="") as out:
        writer=csv.DictWriter(out,fieldnames=fields,delimiter="\t",extrasaction="ignore")
        writer.writeheader()
        for row in rows:
            writer.writerow({k:json.dumps(v,separators=(",",":")) if isinstance(v,(dict,list)) else v
                             for k,v in row.items()})


def _resolve_repeat(feature, lengths):
    """Prefer a literal ID. Only recover a legacy .fasta or chunk alias if unique."""
    seq = feature["chr"]
    if seq in lengths:
        return normalise_chunk_feature(feature, lengths)
    aliases = []
    if seq + ".fasta" in lengths:
        aliases.append(seq + ".fasta")
    chunk = re.fullmatch(r"(.+)(_chunk\d+_\d+_\d+)", seq)
    if chunk:
        for chrom in (chunk[1], chunk[1] + ".fasta"):
            if chrom in lengths:
                aliases.append(chrom + chunk[2])
    if not aliases:
        return None
    if len(aliases) != 1 or (chunk and aliases[0] != seq + ".fasta" and aliases[0] in lengths):
        raise ValueError(f"Ambiguous TRF sequence alias {seq!r} at line {feature.get('line')}")
    result = normalise_chunk_feature(dict(feature, chr=aliases[0]), lengths)
    result.update(input_chr=seq, input_start=feature["start"], input_end=feature["end"])
    return result


def run_species(job):
    record, output, params = job
    species = record["species"]
    lengths = record["lengths"]
    for chrom,size in lengths.items():
        if not isinstance(chrom,str) or not chrom or type(size) is not int or size <= 0:
            raise ValueError("Invalid chromosome lengths")
    path = Path(record["trf"])
    output = Path(output)/species
    output.mkdir(parents=True,exist_ok=False)
    packed={chrom:array("Q") for chrom in lengths}
    period_records={chrom:array("I") for chrom in lengths}
    end_motifs={chrom:bytearray() for chrom in lengths}
    scanned=matched=unknown=0
    for f in iter_repeat_features(path,source="TRF",errors="raise"):
        scanned += 1
        f = _resolve_repeat(f, lengths)
        if f is None:
            unknown += 1
            continue
        packed[f["chr"]].extend([f["start"],f["end"]]);matched += 1
        period_records[f["chr"]].append(f.get('period',0))
        end_motifs[f["chr"]].append(int(f.get('period')==6 and str(f.get('consensus','')).upper() in _END_MOTIFS))
    rows=[]; coverage=[]; beds=[]; legacy_beds=[]
    for chrom,size in lengths.items():
        values=packed.pop(chrom);intervals=list(zip(values[::2],values[1::2]))
        union=union_intervals(intervals)
        raw_cov=coverage_bins(intervals,size,params["binSize"])
        union_cov=coverage_bins(union,size,params["binSize"])
        result=infer_peak(union_cov,size,params["binSize"],params["seedWindow"],params["extendFraction"])
        legacy=infer_peak(raw_cov,size,params["binSize"],params["seedWindow"],params["extendFraction"],legacy=True)
        row=dict(species=species,chr=chrom,length=size,recordCount=len(intervals),
                 totalUnionBp=sum(union_cov),totalRecordBp=sum(raw_cov),candidate=result,legacy=legacy,
                 status="repeat_enrichment_candidate" if result else "no_TRF_support",
                 method="TRF-density-union",parameters=params,
                 interpretation="TRF enrichment candidate; functional centromere unverified")
        if result:
            row['repeatComposition']=characterize(intervals,period_records[chrom],end_motifs[chrom],result['start'],result['end'])
            row['touchesChromosomeEnd']=result['start']==0 or result['end']==size
        if result:
            refs=[r for r in record.get("references",[]) if r["chr"]==chrom]
            row["comparison"]=compare_intervals(result,refs)
            for comp in row['comparison']:
                comp['referenceRepeatComposition']=characterize(intervals,period_records[chrom],end_motifs[chrom],comp['referenceStart'],comp['referenceEnd'])
            beds.append((chrom,result["start"],result["end"],"TRF-density",result["density"]))
        if legacy:
            legacy_beds.append((chrom,legacy["start"],legacy["end"],"Legacy-TRF-sum",legacy["density"]))
        rows.append(row)
        for i,(raw,unique) in enumerate(zip(raw_cov,union_cov)):
            start=i*params["binSize"];end=min(size,start+params["binSize"])
            coverage.append(dict(chr=chrom,start=start,end=end,recordBp=raw,unionBp=unique,
                                 recordDensity=raw/(end-start),unionDensity=unique/(end-start)))
    for name,records in [("candidates.bed",beds),("legacy_candidates.bed",legacy_beds)]:
        with (output/name).open("w") as out:
            for r in records:
                out.write("\t".join(map(str,r))+"\n")
    (output/"candidates.json").write_text(json.dumps(rows,separators=(",",":")))
    write_tsv(output/"coverage.tsv",coverage,["chr","start","end","recordBp","unionBp","recordDensity","unionDensity"])
    report=dict(species=species,source=str(path.resolve()),sha256=sha256(path),scanned=scanned,
                matched=matched,unknownChromosomeRows=unknown,chromosomes=len(lengths),
                supportedCandidates=len(beds),parameters=params,
                sourceScope="Caller-supplied input; use whole-genome TRF, not a subset around existing candidates",
                sourceLengthSha256=hashlib.sha256(json.dumps(lengths,sort_keys=True).encode()).hexdigest())
    (output/"run.json").write_text(json.dumps(report,indent=2))
    return dict(report=report,rows=rows)


def run_manifest(manifest, output, threads=1, bin_size=100000, seed_window=500000, extend_fraction=.30):
    if type(bin_size) is not int or bin_size<=0 or type(seed_window) is not int or seed_window<bin_size:
        raise ValueError("Require positive bin size and seed window >= bin size")
    if not 0<extend_fraction<=1 or not 1<=threads<=4:
        raise ValueError("Extension fraction must be in (0,1]; threads in [1,4]")
    manifest=Path(manifest);output=Path(output)
    records=json.loads(manifest.read_text())
    if not isinstance(records,list) or not records:
        raise ValueError("Manifest must be a nonempty list")
    seen=set()
    for r in records:
        name=r["species"]
        if not name or name in seen or name in {".",".."} or Path(name).name!=name or "/" in name or "\\" in name:
            raise ValueError("Invalid or duplicate species")
        seen.add(name)
        trf=Path(r["trf"])
        if not trf.is_absolute():r["trf"]=str((manifest.parent/trf).resolve())
        if not Path(r["trf"]).is_file():raise FileNotFoundError(r["trf"])
        for ref in r.get("references",[]):
            if ref["chr"] not in r["lengths"] or not 0<=ref["start"]<ref["end"]<=r["lengths"][ref["chr"]]:
                raise ValueError("Reference candidate outside native chromosome")
    output.mkdir(parents=True,exist_ok=False)
    params=dict(binSize=bin_size,seedWindow=seed_window,effectiveSeedWindow=(seed_window//bin_size)*bin_size,
                extendFraction=extend_fraction,coverage="interval union",legacyComparison="summed records")
    jobs=[(r,str(output),params) for r in records]
    if threads==1:results=[run_species(j) for j in jobs]
    else:
        with ProcessPoolExecutor(max_workers=threads) as pool:results=list(pool.map(run_species,jobs))
    rows=[row for result in results for row in result["rows"]]
    (output/"all_candidates.json").write_text(json.dumps(rows,separators=(",",":")))
    comparison=[]
    for row in rows:
        base=dict(species=row["species"],chr=row["chr"],status=row["status"],
                  candidateStart=(row["candidate"] or {}).get("start"),candidateEnd=(row["candidate"] or {}).get("end"),
                  unionDensity=(row["candidate"] or {}).get("density"),
                  legacyStart=(row["legacy"] or {}).get("start"),legacyEnd=(row["legacy"] or {}).get("end"),
                  legacyRecordDensity=(row["legacy"] or {}).get("density"))
        for comp in row.get("comparison") or [{}]:comparison.append(dict(base,**comp))
    write_tsv(output/"comparison.tsv",comparison,["species","chr","status","candidateStart","candidateEnd","unionDensity",
              "legacyStart","legacyEnd","legacyRecordDensity","referenceId","referenceStart","referenceEnd","overlapBp",
              "candidateOverlapFraction","referenceOverlapFraction","intersectionOverUnion","midpointDistanceBp"])
    (output/"run.json").write_text(json.dumps(dict(status="complete",parameters=params,
        inputs=[r["report"] for r in results],candidateCount=sum(r["report"]["supportedCandidates"] for r in results)),indent=2))
    return rows


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest",type=Path,required=True)
    p.add_argument("--outdir",type=Path,required=True)
    p.add_argument("--threads",type=int,default=1)
    p.add_argument("--bin-size",type=int,default=100000)
    p.add_argument("--seed-window",type=int,default=500000)
    p.add_argument("--extend-fraction",type=float,default=.30)
    a=p.parse_args(argv)
    rows=run_manifest(a.manifest,a.outdir,a.threads,a.bin_size,a.seed_window,a.extend_fraction)
    print(json.dumps(dict(chromosomes=len(rows),supported=sum(r["candidate"] is not None for r in rows),output=str(a.outdir))))


def load_position_audits(directory):
    directory=Path(directory)
    run=json.loads((directory/"run.json").read_text())
    if run.get("status")!="complete":raise ValueError("Incomplete density run")
    rows=json.loads((directory/"all_candidates.json").read_text())
    lookup={(r["species"],r["chr"]):r for r in rows}
    for row in rows:row["coverageBins"]=[]
    for species in dict.fromkeys(r["species"] for r in rows):
        with (directory/species/"coverage.tsv").open() as inp:
            for b in csv.DictReader(inp,delimiter="\t"):
                lookup[species,b["chr"]]["coverageBins"].append([int(b["start"]),int(b["end"]),float(b["unionDensity"]),float(b["recordDensity"])])
    return rows


if __name__=="__main__":main()
