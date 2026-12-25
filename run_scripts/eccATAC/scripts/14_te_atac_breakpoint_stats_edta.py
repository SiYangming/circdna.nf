#!/usr/bin/env python3
"""10_te_atac_breakpoint_stats.py -- full-scale ATAC statistics by ecc TE class.

Breakpoint-level ATAC values come from the existing eccATAC products:
  work/breakpoints/{gkey}.bed      deduplicated 1-bp positions; bp_id = md5(chrom:pos)
  work/signals/{gkey}_bp_ndr.tsv   bp_id, center_mean, flank_mean, ndr_flag (row-aligned)
    center = mean over [pos-50, pos+51); flank = mean of
    [pos-500, pos-250) and [pos+251, pos+501)   (eccATAC/scripts/08_signal.py)

The breakpoint bed is position-deduplicated, so each locus's start / end
breakpoint is mapped onto its unique bp position (n_loci weighted); the
TE-class stratum of a locus breakpoint is the dominant TE class of that locus
(same rule and same class table as the composition analysis).

Tests
  (a) paired Wilcoxon signed-rank: breakpoint center vs local flank
  (b) Kruskal-Wallis across TE class groups
  (c) pairwise Mann-Whitney U (two-sided) + BH FDR
  (d) random genomic background positions (n=--n-bg, seed 42) read with the
      same sample bigWigs -> background center/flank; per class fold vs
      background + Mann-Whitney U + BH FDR

Outputs (--out-dir)
  te_atac_breakpoint_paired_tests.tsv
  te_atac_breakpoint_kw.tsv
  te_atac_breakpoint_pairwise.tsv
  te_atac_background.tsv
  te_atac_class_vs_bg.tsv
"""
from __future__ import annotations

import argparse
import csv
import gzip
import os
import sys
from multiprocessing import Pool

import numpy as np
import pandas as pd
from scipy import stats

csv.field_size_limit(sys.maxsize)

CANON = ["LTR/Gypsy", "LTR/Copia", "LTR/other", "DNA transposon", "LINE",
         "SINE", "RC/Helitron", "Simple repeat", "Low complexity",
         "Satellite", "rRNA", "Unknown/Other", "nonTE"]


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


def load_class_gid(path):
    """uid -> small int group id (CANON index)."""
    gid_of = {g: i for i, g in enumerate(CANON)}
    cls = {}
    with gzip.open(path, "rt") as fh:
        r = csv.reader(fh, delimiter="\t")
        next(r)
        for uid, te, bp, frac in r:
            cls[uid] = gid_of[group_te_class(te)]
    return cls


def class_file(root, gkey):
    import os as _os
    _cf = _os.environ.get("TE_CLASS_FILE")
    if _cf:
        return _cf
    p = os.path.join(root, "work", "repeats", f"{gkey}.uid_te_class.tsv.gz")
    if os.path.exists(p):
        return p
    return os.path.join(root, "work", "te_class", "out", f"{gkey}.uid_te_class.tsv.gz")


def load_samples(root, gkey):
    with open(os.path.join(root, "config", "atac_samples.tsv")) as fh:
        return [r["bigwig"] for r in csv.DictReader(fh, delimiter="\t")
                if r["genome_key"] == gkey]


def load_chromsizes(root, gkey):
    d = {}
    with open(os.path.join(root, "config", "chrom_sizes", f"{gkey}.sizes")) as fh:
        for line in fh:
            c, n = line.split()
            d[c] = int(n)
    return d


def bh_fdr(pvals):
    p = np.asarray(pvals, dtype=np.float64)
    out = np.full_like(p, np.nan)
    ok = np.where(np.isfinite(p))[0]
    m = len(ok)
    if m == 0:
        return out
    idx = ok[np.argsort(p[ok])]
    ranked = p[idx]
    q = ranked * m / np.arange(1, m + 1)
    q = np.minimum.accumulate(q[::-1])[::-1]
    out[idx] = np.minimum(q, 1.0)
    return out


# ---------------- background worker ----------------
_BWS = None
_W = 2000


def _init(bws):
    global _BWS
    import pyBigWig
    _BWS = [pyBigWig.open(p) for p in bws]


def _bg_chunk(chunk):
    out = []
    for idx, chrom, pos in chunk:
        csum = 0.0
        fsum = 0.0
        for bw in _BWS:
            arr = bw.values(chrom, pos - _W, pos + _W, numpy=True)
            arr = np.nan_to_num(np.asarray(arr, dtype=np.float64), nan=0.0)
            csum += arr[_W - 50:_W + 50].mean()
            lf = arr[_W - 500:_W - 250].mean()
            rf = arr[_W + 250:_W + 500].mean()
            fsum += 0.5 * (lf + rf)
        n = len(_BWS)
        out.append((idx, csum / n, fsum / n))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="/home/siyangming/PlanteccDNADB/eccATAC")
    ap.add_argument("--species", nargs="+",
                    default=["Arabidopsis_thaliana", "Solanum_lycopersicum", "Oryza_sativa"])
    ap.add_argument("--out-dir", default=None)
    ap.add_argument("--min-n", type=int, default=100)
    ap.add_argument("--n-bg", type=int, default=10000)
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--procs", type=int, default=24)
    ap.add_argument("--pairwise-max", type=int, default=0,
                    help=">0: cap each pairwise group to this many random values")
    args = ap.parse_args()
    root = args.root
    outdir = args.out_dir or os.path.join(root, "work", "te_class", "out")
    os.makedirs(outdir, exist_ok=True)

    paired_rows, kw_rows, pair_rows, bg_rows, vsbg_rows = [], [], [], [], []

    for gkey in args.species:
        cf = class_file(root, gkey)
        if not os.path.exists(cf):
            print(f"[10] {gkey}: no class file {cf}, skipped", flush=True)
            continue
        cls_gid = load_class_gid(cf)
        print(f"[10] {gkey}: class map {len(cls_gid)} uids", flush=True)

        # ---- breakpoint position table (dedup 1-bp) ----
        bp_path = os.path.join(root, "work", "breakpoints", f"{gkey}.bed")
        ndr_path = os.path.join(root, "work", "signals", f"{gkey}_bp_ndr.tsv")
        bp = pd.read_csv(bp_path, sep="\t", header=None, usecols=[0, 1],
                         names=["chrom", "pos"], dtype={"chrom": str, "pos": np.int64})
        ndr = pd.read_csv(ndr_path, sep="\t",
                          usecols=["center_mean", "flank_mean"],
                          dtype={"center_mean": np.float32, "flank_mean": np.float32})
        if len(bp) != len(ndr):
            raise SystemExit(f"{gkey}: bp rows {len(bp)} != ndr rows {len(ndr)}")
        codes, uniques = pd.factorize(bp["chrom"], sort=True)
        keys = codes.astype(np.int64) * 10_000_000_000 + bp["pos"].values
        ndr_c = ndr["center_mean"].values.astype(np.float64)
        ndr_f = ndr["flank_mean"].values.astype(np.float64)
        del bp, ndr
        print(f"[10] {gkey}: unique breakpoints={len(keys)}", flush=True)

        # ---- loci -> breakpoint positions + TE class group ----
        loc = pd.read_csv(os.path.join(root, "in", "ecc_beds", f"{gkey}.bed"),
                          sep="\t", header=None, usecols=[0, 1, 2, 3],
                          names=["chrom", "start", "end", "uid"],
                          dtype={"chrom": str, "start": np.int64, "end": np.int64,
                                 "uid": str})
        cmap = {c: i for i, c in enumerate(uniques)}
        lcode = loc["chrom"].map(cmap)
        gid = loc["uid"].map(lambda u: cls_gid.get(u, -1))
        sel = (lcode.notna() & (gid >= 0)).values
        lc = lcode.values[sel].astype(np.int64)
        gids = gid.values[sel].astype(np.int8)
        st = loc["start"].values[sel]
        en = loc["end"].values[sel]
        del loc, lcode, gid
        ks = lc * 10_000_000_000 + st
        ke = lc * 10_000_000_000 + (en - 1)
        has_end = (en - 1) != st
        idx_s = np.searchsorted(keys, ks)
        ok_s = idx_s < len(keys)
        idx_s_clip = np.clip(idx_s, 0, len(keys) - 1)
        if not np.all(keys[idx_s_clip[ok_s]] == ks[ok_s]):
            raise SystemExit(f"{gkey}: start breakpoint not found in breakpoints bed")
        idx_e = np.searchsorted(keys, ke)
        ok_e = has_end & (idx_e < len(keys))
        idx_e_clip = np.clip(idx_e, 0, len(keys) - 1)
        if not np.all(keys[idx_e_clip[ok_e]] == ke[ok_e]):
            raise SystemExit(f"{gkey}: end breakpoint not found in breakpoints bed")
        print(f"[10] {gkey}: loci with TE class={len(gids)} "
              f"start_bp={int(ok_s.sum())} end_bp={int(ok_e.sum())}", flush=True)

        # per (breakpoint_type, group) arrays
        arrs = {}
        for gi, g in enumerate(CANON):
            m = gids == gi
            if not m.any():
                continue
            s_idx = idx_s_clip[m & ok_s]
            arrs[("start", g)] = (ndr_c[s_idx], ndr_f[s_idx])
            em = m & ok_e
            e_idx = idx_e_clip[em]
            arrs[("end", g)] = (ndr_c[e_idx], ndr_f[e_idx])
        del ks, ke, idx_s, idx_e, ok_s, ok_e, idx_s_clip, idx_e_clip, gids

        # ---------- (a) paired center vs flank ----------
        for bp_type in ("start", "end"):
            for g in CANON:
                if (bp_type, g) not in arrs:
                    continue
                c, f = arrs[(bp_type, g)]
                n = len(c)
                mc, mf = float(np.median(c)), float(np.median(f))
                row = [gkey, bp_type, g, n, f"{mc:.5f}", f"{float(np.mean(c)):.5f}",
                       f"{float(np.percentile(c, 25)):.5f}",
                       f"{float(np.percentile(c, 75)):.5f}",
                       f"{mf:.5f}", f"{float(np.mean(f)):.5f}",
                       (f"{mc / mf:.4f}" if mf > 0 else "NA"),
                       f"{float(np.mean(c < f)):.4f}"]
                if n >= args.min_n:
                    try:
                        stat, p = stats.wilcoxon(c, f, zero_method="wilcox",
                                                 alternative="two-sided")
                    except ValueError:
                        stat, p = float("nan"), float("nan")
                    row += [f"{stat:.3e}", f"{p:.3e}"]
                else:
                    row += ["NA", "NA"]
                paired_rows.append(row)
                print(f"[10] {gkey} {bp_type} {g}: n={n} med_c={mc:.4f} med_f={mf:.4f}",
                      flush=True)

        # ---------- (b) KW + (c) pairwise ----------
        rng = np.random.default_rng(args.seed)
        for bp_type in ("start", "end"):
            groups = [g for g in CANON
                      if (bp_type, g) in arrs and len(arrs[(bp_type, g)][0]) >= args.min_n]
            if len(groups) < 2:
                continue
            samples = [arrs[(bp_type, g)][0].astype(np.float64) for g in groups]
            H, p = stats.kruskal(*samples)
            n_total = int(sum(len(s) for s in samples))
            eps2 = H / (n_total - 1)
            kw_rows.append([gkey, bp_type, len(groups), n_total, ";".join(groups),
                            f"{H:.3f}", f"{p:.3e}", f"{eps2:.5f}"])
            print(f"[10] {gkey} {bp_type}: KW H={H:.1f} p={p:.3e} k={len(groups)} N={n_total}",
                  flush=True)
            del samples
            med = {g: float(np.median(arrs[(bp_type, g)][0])) for g in groups}
            for i in range(len(groups)):
                for j in range(i + 1, len(groups)):
                    g1, g2 = groups[i], groups[j]
                    x = arrs[(bp_type, g1)][0]
                    y = arrs[(bp_type, g2)][0]
                    if args.pairwise_max > 0:
                        if len(x) > args.pairwise_max:
                            x = rng.choice(x, args.pairwise_max, replace=False)
                        if len(y) > args.pairwise_max:
                            y = rng.choice(y, args.pairwise_max, replace=False)
                    U, pv = stats.mannwhitneyu(x, y, alternative="two-sided")
                    r = 2.0 * U / (len(x) * len(y)) - 1.0
                    pair_rows.append([gkey, bp_type, g1, g2, len(x), len(y),
                                      f"{med[g1]:.5f}", f"{med[g2]:.5f}",
                                      f"{med[g1] - med[g2]:.5f}",
                                      f"{U:.3e}", f"{r:.4f}", f"{pv:.3e}"])
            print(f"[10] {gkey} {bp_type}: pairwise done", flush=True)

        # ---------- (d) random genomic background ----------
        chrom_len = load_chromsizes(root, gkey)
        bws = load_samples(root, gkey)
        rngb = np.random.default_rng(args.seed)
        chroms = [c for c in sorted(chrom_len) if chrom_len[c] > 2 * _W + 1]
        pr = np.array([chrom_len[c] for c in chroms], dtype=np.float64)
        pr = pr / pr.sum()
        pick = rngb.choice(len(chroms), size=args.n_bg, p=pr)
        bg_meta = []
        for idx, ci in enumerate(pick):
            c = chroms[int(ci)]
            pos = int(rngb.integers(_W, chrom_len[c] - _W))
            bg_meta.append((idx, c, pos))
        chunks = [bg_meta[i:i + 200] for i in range(0, len(bg_meta), 200)]
        bg_c = np.full(len(bg_meta), np.nan)
        bg_f = np.full(len(bg_meta), np.nan)
        with Pool(args.procs, initializer=_init, initargs=(bws,)) as pool:
            for out in pool.imap_unordered(_bg_chunk, chunks):
                for idx, c, f in out:
                    bg_c[idx] = c
                    bg_f[idx] = f
        bg_c = bg_c[np.isfinite(bg_c)]
        bg_f = bg_f[np.isfinite(bg_f)]
        bg_med = float(np.median(bg_c))
        bg_rows.append([gkey, len(bg_c), f"{bg_med:.5f}", f"{float(np.mean(bg_c)):.5f}",
                        f"{float(np.median(bg_f)):.5f}", f"{float(np.mean(bg_f)):.5f}",
                        f"{float(np.mean(bg_c < bg_f)):.4f}"])
        print(f"[10] {gkey}: background n={len(bg_c)} median_center={bg_med:.4f}", flush=True)

        for bp_type in ("start", "end"):
            for g in CANON:
                if (bp_type, g) not in arrs:
                    continue
                c = arrs[(bp_type, g)][0]
                if len(c) < args.min_n:
                    continue
                mc = float(np.median(c))
                U, pv = stats.mannwhitneyu(c, bg_c, alternative="two-sided")
                vsbg_rows.append([gkey, bp_type, g, len(c), f"{mc:.5f}",
                                  f"{bg_med:.5f}",
                                  (f"{mc / bg_med:.4f}" if bg_med > 0 else "NA"),
                                  f"{U:.3e}", f"{pv:.3e}"])
        print(f"[10] {gkey}: class vs background done", flush=True)
        del arrs

    # ---------------- BH FDR + write ----------------
    def write_with_fdr(path, header, rows, p_idx):
        ps = [float(r[p_idx]) if r[p_idx] not in ("NA", "") else np.nan for r in rows]
        qs = bh_fdr(ps)
        with open(path, "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(header + ["fdr_bh"])
            for r, q in zip(rows, qs):
                w.writerow(r + ["NA" if not np.isfinite(q) else f"{q:.3e}"])
        print(f"[10] wrote {path} ({len(rows)} rows)", flush=True)

    write_with_fdr(os.path.join(outdir, "te_atac_breakpoint_paired_tests.tsv"),
                   ["genome_key", "breakpoint", "te_class_group", "n",
                    "median_center", "mean_center", "q25_center", "q75_center",
                    "median_flank", "mean_flank", "fold_median_center_vs_flank",
                    "frac_center_lt_flank", "wilcoxon_stat", "p_value"],
                   paired_rows, 13)
    with open(os.path.join(outdir, "te_atac_breakpoint_kw.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["genome_key", "breakpoint", "k_groups", "n_total", "groups",
                    "H_stat", "p_value", "epsilon2"])
        w.writerows(kw_rows)
    print(f"[10] wrote te_atac_breakpoint_kw.tsv ({len(kw_rows)} rows)", flush=True)

    if pair_rows:
        qs = np.full(len(pair_rows), np.nan)
        strat = [(r[0], r[1]) for r in pair_rows]
        for s in sorted(set(strat)):
            idx = [i for i, v in enumerate(strat) if v == s]
            q = bh_fdr([float(pair_rows[i][11]) for i in idx])
            for i, qv in zip(idx, q):
                qs[i] = qv
        with open(os.path.join(outdir, "te_atac_breakpoint_pairwise.tsv"),
                  "w", newline="") as fh:
            w = csv.writer(fh, delimiter="\t", lineterminator="\n")
            w.writerow(["genome_key", "breakpoint", "group1", "group2", "n1", "n2",
                        "median1", "median2", "delta_median", "U_stat",
                        "rank_biserial", "p_value", "fdr_bh"])
            for r, q in zip(pair_rows, qs):
                w.writerow(r + ["NA" if not np.isfinite(q) else f"{q:.3e}"])
        print(f"[10] wrote te_atac_breakpoint_pairwise.tsv ({len(pair_rows)} rows)",
              flush=True)

    with open(os.path.join(outdir, "te_atac_background.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["genome_key", "n_bg", "bg_median_center", "bg_mean_center",
                    "bg_median_flank", "bg_mean_flank", "bg_frac_center_lt_flank"])
        w.writerows(bg_rows)
    print(f"[10] wrote te_atac_background.tsv ({len(bg_rows)} rows)", flush=True)

    write_with_fdr(os.path.join(outdir, "te_atac_class_vs_bg.tsv"),
                   ["genome_key", "breakpoint", "te_class_group", "n",
                    "median_center", "bg_median_center", "fold_vs_bg",
                    "U_stat", "p_value"],
                   vsbg_rows, 8)


if __name__ == "__main__":
    main()
