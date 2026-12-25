#!/usr/bin/env python3
"""05_signal.py -- pyBigWig signal at ecc loci and NDR flag at breakpoints.

Per species:
  work/signals/<gkey>_loci.tsv      uid, atac_signal_mean, atac_signal_max
  work/signals/<gkey>_bp_ndr.tsv    bp_id, center_mean, flank_mean, ndr_flag

Signal is computed per sample first (bigWigs are clN-scaled), then:
  mean = mean over samples of interval means (NaN-aware)
  max  = max over samples of interval maxima
NDR: center [pos-50,pos+51) vs flanks [pos-500,pos-250) and [pos+251,pos+501);
     flag = center < 0.8 * mean(left, right) and flank > 0.
"""
from __future__ import annotations

import argparse
import csv
import os
import sys
import warnings
from multiprocessing import Pool

import numpy as np
import pyBigWig

warnings.filterwarnings("ignore", category=RuntimeWarning)

ROOT = os.environ.get("ECCATAC_ROOT", "/home/siyangming/PlanteccDNADB/eccATAC")
csv.field_size_limit(sys.maxsize)

# globals inherited by forked workers
G_START = None
G_END = None
G_UID = None
G_BWS = None
G_MODE = None
G_CHROM = None
G_CHROM_LEN = None
G_TMPDIR = None
G_TAG = None


def load_samples(gkey):
    with open(os.path.join(ROOT, "config", "atac_samples.tsv")) as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["genome_key"] == gkey]
    return [r["bigwig"] for r in rows]


def load_chromsizes(gkey):
    d = {}
    with open(os.path.join(ROOT, "config", "chrom_sizes", f"{gkey}.sizes")) as fh:
        for line in fh:
            c, n = line.split()
            d[c] = int(n)
    return d


def read_blocks(path, ncols_start=1, ncols_end=2, ncols_uid=3):
    """Yield (chrom, starts, ends, uids) for consecutive same-chrom lines."""
    chrom = None
    starts, ends, uids = [], [], []
    with open(path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) <= ncols_uid:
                continue
            c = p[0]
            if chrom is not None and c != chrom:
                yield chrom, np.asarray(starts, dtype=np.int64), \
                    np.asarray(ends, dtype=np.int64), uids
                starts, ends, uids = [], [], []
            chrom = c
            starts.append(int(p[ncols_start]))
            ends.append(int(p[ncols_end]))
            uids.append(p[ncols_uid])
    if chrom is not None:
        yield chrom, np.asarray(starts, dtype=np.int64), \
            np.asarray(ends, dtype=np.int64), uids


def make_chunks(starts, span=10_000_000):
    n = len(starts)
    out = []
    i = 0
    while i < n:
        j = i + 1
        while j < n and starts[j] - starts[i] < span:
            j += 1
        out.append((i, j))
        i = j
    return out


def build_loci_tasks(starts, ends, span=5_000_000, long_max=0,
                     long_group=2000):
    """Tasks with bounded genomic span; long loci are grouped (stats-based)."""
    n = len(starts)
    tasks = []
    i = 0
    while i < n:
        if ends[i] - starts[i] > long_max:
            j = i
            while j < n and (j - i) < long_group and (ends[j] - starts[j]) > long_max:
                j += 1
            tasks.append((i, j, 0, 0, "long"))
            i = j
            continue
        j = i + 1
        while j < n and (ends[j] - starts[j]) <= long_max \
                and (ends[j] - starts[i]) < span:
            j += 1
        reg_end = int(min(ends[j - 1], starts[i] + span))
        tasks.append((i, j, int(starts[i]), reg_end, "short"))
        i = j
    return tasks


def worker(task):
    i0, i1, reg_start, reg_end, kind = task
    starts = G_START[i0:i1]
    ends = G_END[i0:i1]
    uids = G_UID[i0:i1]
    n = len(starts)
    reg_end = min(reg_end, G_CHROM_LEN)
    reg_start = max(0, reg_start)

    if G_MODE == "loci":
        out = os.path.join(G_TMPDIR, f"{G_TAG}_loci_{i0}.tsv")
        # long loci: query pyBigWig directly, never materialise a huge array
        if kind == "long":
            handles = [pyBigWig.open(p) for p in G_BWS]
            with open(out, "w") as fh:
                for k in range(n):
                    s0 = int(starts[k])
                    e0 = min(int(ends[k]), G_CHROM_LEN)
                    ms, xs = [], []
                    for bw in handles:
                        m = bw.stats(G_CHROM, s0, e0, type="mean")[0]
                        x = bw.stats(G_CHROM, s0, e0, type="max")[0]
                        if m is not None:
                            ms.append(m)
                        if x is not None:
                            xs.append(x)
                    mean = float(np.mean(ms)) if ms else np.nan
                    mx = float(np.max(xs)) if xs else np.nan
                    if np.isfinite(mean):
                        fh.write(f"{uids[k]}\t{mean:.6f}\t{mx:.6f}\n")
                    else:
                        fh.write(f"{uids[k]}\tNA\tNA\n")
            for bw in handles:
                bw.close()
            return out

        sums = np.zeros(n, dtype=np.float64)
        cnt = np.zeros(n, dtype=np.int32)
        maxs = np.full(n, np.nan, dtype=np.float64)
        B = 1024
        base = (reg_start // B) * B
        pad_left = reg_start - base
        nblk = (reg_end - base + B - 1) // B
        for bw_path in G_BWS:
            bw = pyBigWig.open(bw_path)
            arr = bw.values(G_CHROM, reg_start, reg_end, numpy=True)
            bw.close()
            arr = np.asarray(arr, dtype=np.float64)
            nanmask = np.isnan(arr)
            ps = np.concatenate(([0.0], np.cumsum(np.where(nanmask, 0.0, arr))))
            a = np.clip(starts - reg_start, 0, len(arr))
            b = np.clip(ends - reg_start, 0, len(arr))
            ok = b > a
            va = a[ok]
            vb = b[ok]
            num = ps[vb] - ps[va]
            den = (vb - va).astype(np.float64)   # interval length; gaps count as 0
            mean = np.full(n, np.nan)
            mean[ok] = np.where(den > 0, num / np.maximum(den, 1), np.nan)
            valid = np.isfinite(mean)
            sums[valid] += mean[valid]
            cnt[valid] += 1

            # exact base-level max via 1-kb block maxima + edge scans
            padded = np.full(nblk * B, np.nan, dtype=np.float64)
            padded[pad_left:pad_left + len(arr)] = arr
            with np.errstate(invalid="ignore"):
                bm = np.nanmax(padded.reshape(nblk, B), axis=1)
            la = np.clip(starts - base, 0, nblk * B)
            lb = np.clip(ends - base, 0, nblk * B)
            for k in np.where(ok)[0]:
                aa = int(la[k]); bb = int(lb[k])
                if bb <= aa:
                    continue
                b0 = (aa + B - 1) // B
                b1 = bb // B
                m = np.nan
                if aa < min(bb, b0 * B):
                    m = np.nanmax(padded[aa:min(bb, b0 * B)])
                if b1 > b0:
                    mm = np.nanmax(bm[b0:b1])
                    if np.isfinite(mm) and (not np.isfinite(m) or mm > m):
                        m = mm
                if b1 * B < bb:
                    mm = np.nanmax(padded[max(aa, b1 * B):bb])
                    if np.isfinite(mm) and (not np.isfinite(m) or mm > m):
                        m = mm
                if np.isfinite(m) and (not np.isfinite(maxs[k]) or m > maxs[k]):
                    maxs[k] = m
        out = os.path.join(G_TMPDIR, f"{G_TAG}_loci_{i0}.tsv")
        with open(out, "w") as fh:
            for k in range(n):
                m = sums[k] / cnt[k] if cnt[k] > 0 else np.nan
                mx = maxs[k]
                fh.write(f"{uids[k]}\t{m:.6f}\t{mx:.6f}\n" if np.isfinite(m)
                         else f"{uids[k]}\tNA\tNA\n")
        return out

    # ---- NDR -------------------------------------------------------------
    csum = np.zeros(n, dtype=np.float64)
    ccnt = np.zeros(n, dtype=np.int32)
    lsum = np.zeros(n, dtype=np.float64)
    lcnt = np.zeros(n, dtype=np.int32)
    rsum = np.zeros(n, dtype=np.float64)
    rcnt = np.zeros(n, dtype=np.int32)

    for bw_path in G_BWS:
        bw = pyBigWig.open(bw_path)
        arr = bw.values(G_CHROM, reg_start, reg_end, numpy=True)
        bw.close()
        arr = np.asarray(arr, dtype=np.float64)
        nanmask = np.isnan(arr)
        ps = np.concatenate(([0.0], np.cumsum(np.where(nanmask, 0.0, arr))))

        def interval_mean(s, e):
            a = np.clip(s - reg_start, 0, len(arr))
            b = np.clip(e - reg_start, 0, len(arr))
            ok = b > a
            out = np.full(n, np.nan)
            va = a[ok]; vb = b[ok]
            den = (vb - va).astype(np.float64)
            out[ok] = np.where(den > 0, (ps[vb] - ps[va]) / np.maximum(den, 1), np.nan)
            return out

        cm = interval_mean(starts - 50, starts + 51)
        lm = interval_mean(starts - 500, starts - 250 + 1)
        rm = interval_mean(starts + 251, starts + 501)
        for tgt, val in ((0, cm), (1, lm), (2, rm)):
            v = np.isfinite(val)
            if tgt == 0:
                csum[v] += val[v]; ccnt[v] += 1
            elif tgt == 1:
                lsum[v] += val[v]; lcnt[v] += 1
            else:
                rsum[v] += val[v]; rcnt[v] += 1

    out = os.path.join(G_TMPDIR, f"{G_TAG}_ndr_{i0}.tsv")
    with open(out, "w") as fh:
        for k in range(n):
            cm = csum[k] / ccnt[k] if ccnt[k] > 0 else np.nan
            lm = lsum[k] / lcnt[k] if lcnt[k] > 0 else np.nan
            rm = rsum[k] / rcnt[k] if rcnt[k] > 0 else np.nan
            flanks = [x for x in (lm, rm) if np.isfinite(x)]
            if not np.isfinite(cm) or not flanks:
                fh.write(f"{uids[k]}\tNA\tNA\tNA\n")
                continue
            flank = float(np.mean(flanks))
            flag = "TRUE" if (flank > 0 and cm < 0.8 * flank) else "FALSE"
            fh.write(f"{uids[k]}\t{cm:.6f}\t{flank:.6f}\t{flag}\n")
    return out


def run(gkey, mode, procs):
    chrom_sizes = load_chromsizes(gkey)
    bws = load_samples(gkey)
    if not bws:
        raise SystemExit(f"no bigWigs for {gkey}")
    tmpdir = os.path.join(ROOT, "work", "signals", f"{gkey}_parts")
    os.makedirs(tmpdir, exist_ok=True)

    if mode in ("loci", "both"):
        src = os.path.join(ROOT, "in", "ecc_beds", f"{gkey}.bed")
        out_path = os.path.join(ROOT, "work", "signals", f"{gkey}_loci.tsv")
        run_pass(gkey, src, out_path, "loci", bws, chrom_sizes, tmpdir, procs)
    if mode in ("ndr", "both"):
        src = os.path.join(ROOT, "work", "breakpoints", f"{gkey}.bed")
        out_path = os.path.join(ROOT, "work", "signals", f"{gkey}_bp_ndr.tsv")
        run_pass(gkey, src, out_path, "ndr", bws, chrom_sizes, tmpdir, procs)


def run_pass(gkey, src, out_path, mode, bws, chrom_sizes, tmpdir, procs):
    global G_START, G_END, G_UID, G_BWS, G_MODE, G_CHROM, G_CHROM_LEN, G_TMPDIR, G_TAG
    G_BWS = bws
    G_MODE = mode
    G_TMPDIR = tmpdir
    header = "uid\tatac_signal_mean\tatac_signal_max\n" if mode == "loci" else \
             "bp_id\tcenter_mean\tflank_mean\tndr_flag\n"
    n_total = 0
    with open(out_path, "w") as out:
        out.write(header)
        for chrom, starts, ends, uids in read_blocks(src):
            if chrom not in chrom_sizes:
                print(f"[05] {gkey}: skip unknown chrom {chrom}", file=sys.stderr)
                continue
            G_START, G_END, G_UID = starts, ends, uids
            G_CHROM = chrom
            G_CHROM_LEN = chrom_sizes[chrom]
            if mode == "loci":
                tasks = build_loci_tasks(starts, ends)
            else:
                chunks = make_chunks(starts)
                tasks = [(i0, i1, int(starts[i0]), int(ends[i0:i1].max()), "short")
                         for (i0, i1) in chunks]
            G_TAG = f"{gkey}_{mode}_{chrom.replace('/', '_')}"
            with Pool(procs) as pool:
                paths = pool.map(worker, tasks)
            for p in paths:
                with open(p) as fh:
                    for line in fh:
                        out.write(line)
                n_total += 1
                os.remove(p)
            print(f"[05] {gkey} {mode} {chrom}: {len(starts)} rows in {len(tasks)} chunks",
                  flush=True)
    print(f"[05] {gkey} {mode} DONE -> {out_path} ({n_total} chunks)", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--species", action="append", required=True)
    ap.add_argument("--mode", choices=["loci", "ndr", "both"], default="both")
    ap.add_argument("--procs", type=int, default=16)
    args = ap.parse_args()
    for gkey in args.species:
        print(f"[05] ===== {gkey} =====", flush=True)
        run(gkey, args.mode, args.procs)


if __name__ == "__main__":
    main()
