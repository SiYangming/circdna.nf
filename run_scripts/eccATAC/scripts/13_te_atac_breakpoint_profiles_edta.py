#!/usr/bin/env python3
"""09_te_atac_breakpoint_profiles.py -- ATAC signal around ecc breakpoints by TE class.

For each species with ATAC + RepeatMasker TE class (Arabidopsis_thaliana,
Solanum_lycopersicum, Oryza_sativa) sample up to K loci per major TE-class
group (reservoir, seed 42, loci <=1 Mb with a dominant TE class; nonTE kept as
its own group).  For every sampled locus the two breakpoints are taken
separately: start = locus start, end = locus end - 1 (same convention as
eccATAC/scripts/17_make_class_points.py).

For every breakpoint we read the 26 sample bigWigs (clN-normalised), take the
per-sample mean and average across samples (== eccATAC/scripts/08_signal.py),
and record:
  center  mean over [pos-50, pos+50)
  flank   mean of [pos-500, pos-250) and [pos+250, pos+500)
  ndr     center < 0.8 * flank and flank > 0
  profile 80 x 50 bp bins over [pos-2000, pos+2000)

Outputs (to --out-dir)
  te_atac_breakpoint_profiles.tsv     species, breakpoint, te_class_group, bin,
                                      rel_pos, mean_signal, sem_signal, n_points
  te_atac_breakpoint_points.tsv.gz    per-breakpoint values (sampled)
  te_atac_sampling_summary.tsv        loci available / sampled per group
"""
from __future__ import annotations

import argparse
import csv
import gzip
import os
import random
import sys
from multiprocessing import Pool

import numpy as np

csv.field_size_limit(sys.maxsize)

CANON = ["LTR/Gypsy", "LTR/Copia", "LTR/other", "DNA transposon", "LINE",
         "SINE", "RC/Helitron", "Simple repeat", "Low complexity",
         "Satellite", "rRNA", "Unknown/Other", "nonTE"]

_BWS = None
_W = 2000
_B = 50


def group_te_class(c: str) -> str:
    if c in ("", "NA", "nonTE", None):
        return "nonTE"
    if c.startswith("LTR/Gypsy"):
        return "LTR/Gypsy"
    if c.startswith("LTR/Copia"):
        return "LTR/Copia"
    if c.startswith("LTR"):
        return "LTR/other"
    if c.startswith("DNA"):
        return "DNA transposon"
    if c.startswith("LINE"):
        return "LINE"
    if c.startswith("SINE"):
        return "SINE"
    if c.startswith("RC/"):
        return "RC/Helitron"
    if c == "Simple_repeat":
        return "Simple repeat"
    if c in ("Low_complexity", "AT_rich", "GC_rich"):
        return "Low complexity"
    if c in ("Satellite", "SUBTEL_sat", "Centromere", "Telomere"):
        return "Satellite"
    if c == "rRNA":
        return "rRNA"
    return "Unknown/Other"


class Reservoir:
    def __init__(self, k, seed):
        self.k = k
        self.n = 0
        self.items = []
        self.rng = random.Random(seed)

    def add(self, item):
        self.n += 1
        if len(self.items) < self.k:
            self.items.append(item)
        else:
            j = self.rng.randrange(self.n)
            if j < self.k:
                self.items[j] = item


def _init(bws):
    global _BWS
    import pyBigWig
    _BWS = [pyBigWig.open(p) for p in bws]


def _profile_chunk(chunk):
    """chunk: list of (idx, chrom, pos). Returns list of (idx, center, flank, prof)."""
    nb = 2 * _W // _B
    res = []
    for idx, chrom, pos in chunk:
        prof_sum = np.zeros(nb, dtype=np.float64)
        csum = 0.0
        fsum = 0.0
        for bw in _BWS:
            arr = bw.values(chrom, pos - _W, pos + _W, numpy=True)
            arr = np.nan_to_num(np.asarray(arr, dtype=np.float64), nan=0.0)
            csum += arr[_W - 50:_W + 50].mean()
            lf = arr[_W - 500:_W - 250].mean()
            rf = arr[_W + 250:_W + 500].mean()
            fsum += 0.5 * (lf + rf)
            prof_sum += arr.reshape(nb, _B).mean(axis=1)
        n = len(_BWS)
        res.append((idx, csum / n, fsum / n, prof_sum / n))
    return res


def load_samples(root, gkey):
    with open(os.path.join(root, "config", "atac_samples.tsv")) as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["genome_key"] == gkey]
    return [r["bigwig"] for r in rows]


def load_chromsizes(root, gkey):
    d = {}
    with open(os.path.join(root, "config", "chrom_sizes", f"{gkey}.sizes")) as fh:
        for line in fh:
            c, n = line.split()
            d[c] = int(n)
    return d


def class_file(root, gkey):
    import os as _os
    _cf = _os.environ.get("TE_CLASS_FILE")
    if _cf:
        return _cf
    p = os.path.join(root, "work", "repeats", f"{gkey}.uid_te_class.tsv.gz")
    if os.path.exists(p):
        return p
    return os.path.join(root, "work", "te_class", "out", f"{gkey}.uid_te_class.tsv.gz")


def load_classes(path):
    cls = {}
    counts = {}
    with gzip.open(path, "rt") as fh:
        r = csv.reader(fh, delimiter="\t")
        next(r)
        for uid, te, bp, frac in r:
            g = group_te_class(te)
            cls[uid] = g
            counts[g] = counts.get(g, 0) + 1
    return cls, counts


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="/home/siyangming/PlanteccDNADB/eccATAC")
    ap.add_argument("--species", nargs="+",
                    default=["Arabidopsis_thaliana", "Solanum_lycopersicum", "Oryza_sativa"])
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--k", type=int, default=2000)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--procs", type=int, default=24)
    args = ap.parse_args()
    root = args.root
    outdir = args.out_dir or os.path.join(root, "work", "te_class", "out")
    os.makedirs(outdir, exist_ok=True)

    prof_rows = []
    point_rows = []
    samp_rows = []

    for gkey in args.species:
        cf = class_file(root, gkey)
        if not os.path.exists(cf):
            print(f"[09] {gkey}: missing class file {cf}, skipped", flush=True)
            continue
        cls, class_totals = load_classes(cf)
        chrom_len = load_chromsizes(root, gkey)
        bws = load_samples(root, gkey)
        print(f"[09] {gkey}: classes={len(cls)} bigWigs={len(bws)}", flush=True)

        # ---- reservoir sample K loci per group --------------------------------
        res = {g: Reservoir(args.k, args.seed + i) for i, g in enumerate(CANON)}
        with open(os.path.join(root, "in", "ecc_beds", f"{gkey}.bed")) as fh:
            for line in fh:
                p = line.rstrip("\n").split("\t")
                if len(p) < 4:
                    continue
                g = cls.get(p[3])
                if g is None:
                    continue
                res[g].add((p[3], p[0], int(p[1]), int(p[2])))

        # ---- build breakpoint list (start / end separately) -------------------
        meta = []   # (group, bp_type, uid, chrom, pos)
        for g in CANON:
            r = res[g]
            if r.n == 0:
                continue
            samp_rows.append([gkey, g, class_totals.get(g, 0), len(r.items)])
            for uid, chrom, s, e in r.items:
                for bp_type, pos in (("start", s), ("end", e - 1)):
                    if pos - _W < 0 or pos + _W > chrom_len.get(chrom, 0):
                        continue
                    meta.append((g, bp_type, uid, chrom, pos))
        print(f"[09] {gkey}: sampled loci={sum(len(v.items) for v in res.values())} "
              f"breakpoints={len(meta)}", flush=True)

        # ---- compute signal ---------------------------------------------------
        tasks = [(i, m[3], m[4]) for i, m in enumerate(meta)]
        chunks = [tasks[i:i + 200] for i in range(0, len(tasks), 200)]
        vals = [None] * len(meta)
        with Pool(args.procs, initializer=_init, initargs=(bws,)) as pool:
            done = 0
            for out in pool.imap_unordered(_profile_chunk, chunks):
                for idx, c, f, prof in out:
                    vals[idx] = (c, f, prof)
                done += len(out)
                if done % 5000 < 200:
                    print(f"[09] {gkey}: {done}/{len(meta)}", flush=True)

        nb = 2 * _W // _B
        sums = {}
        sumsq = {}
        counts = {}
        prof_store = {}
        for idx, (g, bp_type, uid, chrom, pos) in enumerate(meta):
            c, f, prof = vals[idx]
            ndr = (f > 0 and c < 0.8 * f)
            point_rows.append([gkey, bp_type, g, uid, chrom, pos,
                               f"{c:.5f}", f"{f:.5f}", "TRUE" if ndr else "FALSE"])
            key = (bp_type, g)
            if key not in sums:
                sums[key] = np.zeros(nb)
                sumsq[key] = np.zeros(nb)
                counts[key] = 0
                prof_store[key] = []
            sums[key] += prof
            sumsq[key] += prof * prof
            counts[key] += 1
            prof_store[key].append(prof.astype(np.float32))
        del vals

        rel = [-_W + _B / 2 + i * _B for i in range(nb)]
        # per class
        for bp_type in ("start", "end"):
            all_prof = []
            for g in CANON:
                if counts.get((bp_type, g), 0) > 0:
                    all_prof.append(prof_store[(bp_type, g)])
            for g in CANON:
                key = (bp_type, g)
                n = counts.get(key, 0)
                if n == 0:
                    continue
                mean = sums[key] / n
                var = np.maximum((sumsq[key] - n * mean * mean) / max(n - 1, 1), 0)
                sem = np.sqrt(var / n)
                mat = np.vstack(prof_store[key])
                med = np.median(mat, axis=0)
                q25 = np.percentile(mat, 25, axis=0)
                q75 = np.percentile(mat, 75, axis=0)
                for i in range(nb):
                    prof_rows.append([gkey, bp_type, g, i, f"{rel[i]:.1f}",
                                      f"{mean[i]:.5f}", f"{sem[i]:.5f}", n,
                                      f"{med[i]:.5f}", f"{q25[i]:.5f}", f"{q75[i]:.5f}"])
            # ALL (pooled sampled breakpoints across TE classes)
            tot_n = sum(counts.get((bp_type, g), 0) for g in CANON)
            if tot_n > 0:
                allmat = np.vstack([m for lst in all_prof for m in lst])
                mean = allmat.mean(axis=0)
                sem = allmat.std(axis=0, ddof=1) / np.sqrt(tot_n)
                med = np.median(allmat, axis=0)
                q25 = np.percentile(allmat, 25, axis=0)
                q75 = np.percentile(allmat, 75, axis=0)
                for i in range(nb):
                    prof_rows.append([gkey, bp_type, "ALL eccDNA", i, f"{rel[i]:.1f}",
                                      f"{mean[i]:.5f}", f"{sem[i]:.5f}", tot_n,
                                      f"{med[i]:.5f}", f"{q25[i]:.5f}", f"{q75[i]:.5f}"])
        print(f"[09] {gkey}: profiles done", flush=True)

    # ---- write -------------------------------------------------------------
    prof_path = os.path.join(outdir, "te_atac_breakpoint_profiles.tsv")
    with open(prof_path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["genome_key", "breakpoint", "te_class_group", "bin", "rel_pos",
                    "mean_signal", "sem_signal", "n_points",
                    "median_signal", "q25_signal", "q75_signal"])
        w.writerows(prof_rows)
    pts_path = os.path.join(outdir, "te_atac_breakpoint_points.tsv.gz")
    with gzip.open(pts_path, "wt", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["genome_key", "breakpoint", "te_class_group", "uid", "chrom", "pos",
                    "center_mean", "flank_mean", "ndr_flag"])
        w.writerows(point_rows)
    samp_path = os.path.join(outdir, "te_atac_sampling_summary.tsv")
    with open(samp_path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["genome_key", "te_class_group", "n_loci_available", "n_loci_sampled"])
        w.writerows(samp_rows)
    print(f"[09] wrote {prof_path}\n[09] wrote {pts_path}\n[09] wrote {samp_path}", flush=True)


if __name__ == "__main__":
    main()
