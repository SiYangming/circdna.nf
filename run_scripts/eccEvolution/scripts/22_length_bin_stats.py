#!/usr/bin/env python3
"""13a_length_bin_stats.py -- 按长度分箱计算 eccDNA vs 背景的 Wilcoxon p 与 Cliff's delta。"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

BINS = [0, 50, 100, 200, 300, 500, 750, 1000, 1500, 2000, 3000,
        5000, 7500, 10000, 20000, 50000, 100000, 1_000_000_000]
LABELS = [f"{a}-{b}" if b < 1_000_000_000 else f">={a}"
          for a, b in zip(BINS[:-1], BINS[1:])]


def calc(x, y):
    x = x.dropna().to_numpy(); y = y.dropna().to_numpy()
    if len(x) < 10 or len(y) < 10:
        return dict(n_obs=len(x), n_bg=len(y), med_obs=np.nan, med_bg=np.nan,
                    delta=np.nan, cliff=np.nan, p=np.nan)
    res = mannwhitneyu(x, y, alternative="two-sided", method="asymptotic")
    u = float(res.statistic)
    return dict(n_obs=len(x), n_bg=len(y),
                med_obs=float(np.median(x)), med_bg=float(np.median(y)),
                delta=float(np.median(x) - np.median(y)),
                cliff=2.0 * u / (len(x) * len(y)) - 1.0,
                p=float(res.pvalue))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--obs", required=True)
    ap.add_argument("--bg", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--frac-col", default="frac_gt_0")
    ap.add_argument("--mean-col", default="mean_phylop")
    args = ap.parse_args()

    obs = pd.read_csv(args.obs, sep="\t", usecols=["length", args.frac_col, args.mean_col])
    bg = pd.read_csv(args.bg, sep="\t", usecols=["length", args.frac_col, args.mean_col])
    obs["length_bin"] = pd.cut(obs["length"], bins=BINS, right=False, labels=LABELS)
    bg["length_bin"] = pd.cut(bg["length"], bins=BINS, right=False, labels=LABELS)
    rows = []
    for lb in LABELS:
        so = obs[obs["length_bin"] == lb]
        sb = bg[bg["length_bin"] == lb]
        sf = calc(so[args.frac_col], sb[args.frac_col])
        sm = calc(so[args.mean_col], sb[args.mean_col])
        rows.append({
            "length_bin": lb,
            "n_obs": sf["n_obs"], "n_bg": sf["n_bg"],
            "med_obs_frac": sf["med_obs"], "med_bg_frac": sf["med_bg"],
            "delta_frac": sf["delta"], "cliff_frac": sf["cliff"], "p_frac": sf["p"],
            "med_obs_mean": sm["med_obs"], "med_bg_mean": sm["med_bg"],
            "delta_mean": sm["delta"], "cliff_mean": sm["cliff"], "p_mean": sm["p"],
        })
        print(f"[13a] {lb}: n={sf['n_obs']:,} p_frac={sf['p']:.3g} "
              f"delta_frac={sf['delta']:+.4f}", flush=True)
    pd.DataFrame(rows).to_csv(args.out, sep="\t", index=False)
    print("[13a] wrote", args.out, flush=True)


if __name__ == "__main__":
    main()
