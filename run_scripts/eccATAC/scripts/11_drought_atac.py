#!/usr/bin/env python3
"""09_drought_atac.py -- link prior rice drought eccDNA regions to stage-A ATAC.

Uses the 8-sample drought differential tables from
eccDiff/archive_D50/differential/
and computes, for each region:
  - fraction covered by consensus ATAC peaks
  - mean ATAC signal across the 7 rice ATAC samples
  - density of NDR-positive eccDNA breakpoints (per Mb)

Outputs:
  out/drought_atac_regions.tsv   per-region metrics
  out/drought_atac_summary.tsv   group summary + Mann-Whitney / Fisher tests
"""
from __future__ import annotations

import csv
import gzip
import os
import subprocess
import sys
from collections import defaultdict

import numpy as np
from scipy.stats import fisher_exact, mannwhitneyu

def _paths():
    d = os.path.dirname(os.path.abspath(__file__))
    for _ in range(10):
        if os.path.isdir(os.path.join(d, "03 整合草稿")) and os.path.exists(os.path.join(d, "00_theme.R")):
            break
        nd = os.path.dirname(d)
        if nd == d:
            break
        d = nd
    if os.path.isdir(os.path.join(d, "02 萃取", "eccATAC")):
        root = os.environ.get("ECCATAC_ROOT", os.path.join(d, "02 萃取", "eccATAC"))
        fig = os.environ.get("ECCATAC_FIGD", os.path.join(root, "out"))
    else:
        root = os.environ.get("ECCATAC_ROOT", "/home/siyangming/PlanteccDNADB/eccATAC")
        fig = os.environ.get("ECCATAC_FIGD", os.path.join(root, "out"))
    os.makedirs(fig, exist_ok=True)
    return root, fig


ROOT, FIG = _paths()
DIFF = "/home/siyangming/_archive/eccDiff_old_20261224/archive_D50/differential"
PEAKS = "/home/siyangming/PlanteccDNADB/ATACseq_results/rice/bwa/merged_library/macs2/narrow_peak/consensus/consensus_peaks.mLb.clN.bed"
BWS = []
with open(os.path.join(ROOT, "config/atac_samples.tsv")) as fh:
    BWS = [r["bigwig"] for r in csv.DictReader(fh, delimiter="\t")
           if r["genome_key"] == "Oryza_sativa"]

import pyBigWig


def parse_region(rid):
    chrom, rest = rid.split(":")
    start, end = rest.split("-")
    return chrom, int(start), int(end)


def load_ndr_true():
    """bp_id set with ndr_flag == TRUE, then bed of those breakpoints."""
    true_ids = set()
    with open(os.path.join(ROOT, "work/signals/Oryza_sativa_bp_ndr.tsv")) as fh:
        r = csv.reader(fh, delimiter="\t")
        next(r)
        for bp, _c, _f, flag in r:
            if flag == "TRUE":
                true_ids.add(bp)
    bed = os.path.join(ROOT, "work/drought_ndr_true.bed")
    with open(bed, "w") as out, open(os.path.join(ROOT, "work/breakpoints/Oryza_sativa.bed")) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if p[3] in true_ids:
                out.write(f"{p[0]}\t{p[1]}\t{p[2]}\t{p[3]}\n")
    return bed, len(true_ids)


def bed_coverage(regions, peaks):
    out = subprocess.run(["bedtools", "coverage", "-a", regions, "-b", peaks],
                         capture_output=True, text=True, check=True).stdout
    d = {}
    for line in out.splitlines():
        p = line.split("\t")
        d[p[3]] = (int(p[4]), int(p[5]), float(p[7]))  # n_feat, bp, frac
    return d


def bed_counts(regions, bed):
    out = subprocess.run(["bedtools", "intersect", "-c", "-a", regions, "-b", bed],
                         capture_output=True, text=True, check=True).stdout
    d = {}
    for line in out.splitlines():
        p = line.split("\t")
        d[p[3]] = int(p[-1])
    return d


def region_signal(regions):
    arr = {}
    for bwf in BWS:
        bw = pyBigWig.open(bwf)
        for line in open(regions):
            p = line.split("\t")
            if p[0] not in bw.chroms():
                arr.setdefault(p[3], []).append(np.nan)
                continue
            L = bw.chroms()[p[0]]
            s, e = min(int(p[1]), L), min(int(p[2]), L)
            v = bw.stats(p[0], s, e, type="mean")[0] if e > s else None
            arr.setdefault(p[3], []).append(np.nan if v is None else v)
        bw.close()
    return {k: float(np.nanmean(v)) for k, v in arr.items()}


def main():
    out_rows = []
    ndr_bed, n_ndr = load_ndr_true()
    print(f"[09] NDR-positive breakpoints: {n_ndr}")
    for tissue, fn in (("Leaf", "CircleMap_Leaf_drought.tsv"),
                       ("Root", "CircleMap_Root_drought.tsv")):
        path = os.path.join(DIFF, fn)
        reg_rows = []
        with open(path) as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                chrom, s, e = parse_region(row["region_id"])
                if chrom not in [str(i) for i in range(1, 13)]:
                    continue
                reg_rows.append((row["region_id"], row["status"], chrom, s, e))
        tmp = os.path.join(ROOT, "work", f"drought_{tissue}.bed")
        with open(tmp, "w") as out:
            for rid, st, c, s, e in reg_rows:
                out.write(f"{c}\t{s}\t{e}\t{rid}\n")
        cov = bed_coverage(tmp, PEAKS)
        ncnt = bed_counts(tmp, ndr_bed)
        bcnt = bed_counts(tmp, os.path.join(ROOT, "work/breakpoints/Oryza_sativa.bed"))
        sig_raw = {}
        for bwf in BWS:
            bw = pyBigWig.open(bwf)
            for line in open(tmp):
                p = line.rstrip("\n").split("\t")
                L = bw.chroms()[p[0]]
                s0, e0 = min(int(p[1]), L), min(int(p[2]), L)
                v = bw.stats(p[0], s0, e0, type="mean")[0] if e0 > s0 else None
                sig_raw.setdefault(p[3], []).append(np.nan if v is None else v)
            bw.close()
        sig = {k: float(np.nanmean(v)) for k, v in sig_raw.items()}
        print(f"[09] {tissue}: {len(sig)} region signals, e.g. "
              f"{list(sig.items())[:1]}", flush=True)
        for rid, st, c, s, e in reg_rows:
            L = e - s
            nf, bp, frac = cov.get(rid, (0, 0, 0.0))
            out_rows.append({
                "tissue": tissue, "region_id": rid, "status": st,
                "chrom": c, "start": s, "end": e, "length": L,
                "peak_n": nf, "peak_bp": bp, "peak_frac": frac,
                "atac_mean": sig.get(rid, np.nan),
                "ndr_n": ncnt.get(rid, 0),
                "bp_n": bcnt.get(rid, 0),
                "ndr_frac": (ncnt.get(rid, 0) / bcnt[rid]) if bcnt.get(rid, 0) else np.nan,
            })

    with open(os.path.join(FIG, "drought_atac_regions.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(out_rows[0]))
        w.writeheader()
        w.writerows(out_rows)

    # group summaries, split by length class
    summary = []
    for tissue in ("Leaf", "Root"):
        for cls, lo, hi in (("<=100kb", 0, 100_000), (">100kb", 100_001, 10**12)):
            sub = [r for r in out_rows if r["tissue"] == tissue
                   and lo <= r["length"] <= hi]
            for status in ("Induced", "Lost", "Absent", "Shared"):
                g = [r for r in sub if r["status"] == status]
                if not g:
                    continue
                summary.append({
                    "tissue": tissue, "length_class": cls, "status": status,
                    "n": len(g),
                    "median_len": int(np.median([r["length"] for r in g])),
                    "peak_frac_mean": round(float(np.mean([r["peak_frac"] for r in g])), 5),
                    "peak_positive_frac": round(float(np.mean([r["peak_n"] > 0 for r in g])), 3),
                    "atac_mean": round(float(np.nanmean([r["atac_mean"] for r in g])), 4),
                    "ndr_frac_mean": round(float(np.nanmean([r["ndr_frac"] for r in g])), 4),
                    "bp_n_mean": round(float(np.mean([r["bp_n"] for r in g])), 1),
                })
            # tests Induced vs Lost
            ind = [r for r in sub if r["status"] == "Induced"]
            lost = [r for r in sub if r["status"] == "Lost"]
            if len(ind) >= 5 and len(lost) >= 5:
                a = [r["peak_frac"] for r in ind]
                b = [r["peak_frac"] for r in lost]
                p_peak = mannwhitneyu(a, b, alternative="two-sided").pvalue
                tab = [[sum(r["peak_n"] > 0 for r in ind), sum(r["peak_n"] == 0 for r in ind)],
                       [sum(r["peak_n"] > 0 for r in lost), sum(r["peak_n"] == 0 for r in lost)]]
                p_open = fisher_exact(tab)[1]
                am = [r["atac_mean"] for r in ind if np.isfinite(r["atac_mean"])]
                bm = [r["atac_mean"] for r in lost if np.isfinite(r["atac_mean"])]
                p_sig = mannwhitneyu(am, bm, alternative="two-sided").pvalue
                an = [r["ndr_frac"] for r in ind if np.isfinite(r["ndr_frac"])]
                bn = [r["ndr_frac"] for r in lost if np.isfinite(r["ndr_frac"])]
                p_ndr = mannwhitneyu(an, bn, alternative="two-sided").pvalue
                summary.append({
                    "tissue": tissue, "length_class": cls,
                    "status": "Induced_vs_Lost",
                    "n": f"{len(ind)}/{len(lost)}",
                    "median_len": "",
                    "peak_frac_mean": f"p={p_peak:.3g}",
                    "peak_positive_frac": f"p={p_open:.3g}",
                    "atac_mean": f"p={p_sig:.3g}",
                    "ndr_frac_mean": f"p={p_ndr:.3g}",
                    "bp_n_mean": "",
                })

    with open(os.path.join(FIG, "drought_atac_summary.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(summary[0]))
        w.writeheader()
        w.writerows(summary)
    print("wrote out/drought_atac_regions.tsv and out/drought_atac_summary.tsv")


if __name__ == "__main__":
    main()
