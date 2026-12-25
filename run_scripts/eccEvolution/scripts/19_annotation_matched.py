#!/usr/bin/env python3
"""11c_annotation_matched.py -- HOMER 注释匹配背景的分层比较。

输入：
  --obs        full_<species>/<prefix>_locus_scores.tsv.gz
  --bg         full_<species>/<prefix>_background.tsv.gz
  --bg-homer   HOMER annotatePeaks 输出（背景 BED 的注释）
  --outdir     输出目录（新目录，不覆盖旧图）
  --tag        Ath / Oryza

输出：
  bg_homer_annotated.tsv.gz   带 HOMER Annotation 的背景表
  anno_matched_stats.tsv      annotation / annotation×length 分层统计
  anno_matched_overall.tsv    raw 与按 observed 注释组成加权的 standardized delta
  category_check.tsv          observed vs background 的注释类别比例
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

BINS = [0, 50, 100, 200, 300, 500, 750, 1000, 1500, 2000, 3000,
        5000, 7500, 10000, 20000, 50000, 100000, 1_000_000_000]
BIN_LABELS = [f"{a}-{b}" if b < 1_000_000_000 else f">={a}"
              for a, b in zip(BINS[:-1], BINS[1:])]


def anno_class_of(s: pd.Series) -> pd.Series:
    return (s.astype(str).str.extract(r"^([A-Za-z_]+)", expand=False)
            .fillna("NA"))


def length_bin_of(length: pd.Series) -> pd.Series:
    return pd.cut(length, bins=BINS, right=False, labels=BIN_LABELS).astype(str)


def calc(x: pd.Series, y: pd.Series, with_p: bool = True):
    x = x.dropna().to_numpy()
    y = y.dropna().to_numpy()
    if len(x) < 10 or len(y) < 10:
        return dict(n_obs=len(x), n_bg=len(y), med_obs=np.nan, med_bg=np.nan,
                    delta_med=np.nan, cliff=np.nan, p=np.nan)
    u = np.nan
    p = np.nan
    if with_p:
        res = mannwhitneyu(x, y, alternative="two-sided", method="asymptotic")
        u = float(res.statistic)
        p = float(res.pvalue)
        cliff = 2.0 * u / (len(x) * len(y)) - 1.0
    else:
        cliff = np.nan  # 不做 p 时也省掉全量排序；只报中位数差
    return dict(n_obs=len(x), n_bg=len(y),
                med_obs=float(np.median(x)), med_bg=float(np.median(y)),
                delta_med=float(np.median(x) - np.median(y)),
                cliff=cliff, p=p)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--obs", required=True)
    ap.add_argument("--bg", required=True)
    ap.add_argument("--bg-homer", required=True)
    ap.add_argument("--outdir", required=True)
    ap.add_argument("--tag", required=True)
    ap.add_argument("--score-type", choices=["phylop", "phastcons", "gerp"],
                    default="phylop")
    args = ap.parse_args()
    if args.score_type == "phastcons":
        metrics = ["frac_ge_0.8", "mean_phastcons", "frac_ge_0.5"]
        keep_metrics = ["mean_phastcons", "frac_ge_0.8", "frac_ge_0.5"]
    elif args.score_type == "gerp":
        metrics = ["frac_gt_0", "mean_gerp"]
        keep_metrics = ["mean_gerp", "frac_gt_0"]
    else:
        metrics = ["frac_gt_0", "mean_phylop"]
        keep_metrics = ["mean_phylop", "frac_gt_0", "frac_gt_1", "frac_lt_0"]
    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    print("[11c] reading HOMER ...", flush=True)
    h = pd.read_csv(args.bg_homer, sep="\t", dtype=str, low_memory=False)
    pid_col = [c for c in h.columns if c.startswith("PeakID")][0]
    h = h[[pid_col, "Annotation"]].rename(
        columns={pid_col: "bg_id", "Annotation": "Annotation_homer"})
    print(f"[11c] homer rows={len(h):,} cols={list(h.columns)}", flush=True)

    print("[11c] reading background ...", flush=True)
    bg = pd.read_csv(args.bg, sep="\t", dtype={"chrom": str, "strand": str})
    bg["bg_id"] = [f"BG{i:08d}" for i in range(len(bg))]
    bg = bg.merge(h, on="bg_id", how="left")
    bg["Annotation"] = bg["Annotation_homer"].fillna("NA")
    bg["anno_class"] = anno_class_of(bg["Annotation"])
    bg["length"] = bg["end"] - bg["start"]
    bg["length_bin"] = length_bin_of(bg["length"])
    keep_bg = (["bg_id", "chrom", "start", "end", "strand", "source_type",
                "Annotation", "anno_class", "length", "length_bin", "n_scored"]
               + keep_metrics)
    bg = bg[[c for c in keep_bg if c in bg.columns]]
    bg.to_csv(out / "bg_homer_annotated.tsv.gz", sep="\t", index=False,
              compression="gzip")
    print(f"[11c] bg annotated rows={len(bg):,} "
          f"unmatched={(bg['Annotation']=='NA').sum():,}", flush=True)

    print("[11c] reading observed ...", flush=True)
    base_obs_cols = ["chrom", "start", "end", "strand", "source_type",
                     "Annotation", "length", "n_scored"]
    obs = pd.read_csv(args.obs, sep="\t",
                      usecols=lambda c: c in (base_obs_cols + keep_metrics),
                      dtype={"chrom": str, "strand": str, "Annotation": str})
    obs["anno_class"] = anno_class_of(obs["Annotation"])
    obs["length"] = obs["end"] - obs["start"]
    obs["length_bin"] = length_bin_of(obs["length"])
    print(f"[11c] observed rows={len(obs):,} classes="
          f"{obs['anno_class'].value_counts().head(8).to_dict()}", flush=True)

    # category composition check
    cat = pd.concat([
        obs["anno_class"].value_counts(normalize=True).rename("obs_pct"),
        bg["anno_class"].value_counts(normalize=True).rename("bg_pct"),
    ], axis=1).fillna(0).reset_index().rename(columns={"index": "anno_class"})
    cat.to_csv(out / "category_check.tsv", sep="\t", index=False)

    rows = []
    # annotation class level
    for cls, sub_obs in obs.groupby("anno_class", observed=True):
        sub_bg = bg[bg["anno_class"] == cls]
        if len(sub_obs) < 50:
            continue
        for metric in metrics:
            st = calc(sub_obs[metric], sub_bg[metric], with_p=True)
            rows.append(dict(scope="anno", anno_class=cls, length_bin="ALL",
                             metric=metric, **st))
    # annotation x length level（只报中位数差，不做全量 p）
    for (cls, lb), sub_obs in obs.groupby(["anno_class", "length_bin"], observed=True):
        if len(sub_obs) < 50:
            continue
        sub_bg = bg[(bg["anno_class"] == cls) & (bg["length_bin"] == lb)]
        for metric in metrics:
            st = calc(sub_obs[metric], sub_bg[metric], with_p=False)
            rows.append(dict(scope="anno_length", anno_class=cls, length_bin=str(lb),
                             metric=metric, **st))
    stats = pd.DataFrame(rows)
    stats.to_csv(out / "anno_matched_stats.tsv", sep="\t", index=False)

    # overall raw vs standardized by observed annotation composition
    overall = []
    for metric in metrics:
        raw = calc(obs[metric], bg[metric], with_p=True)
        cls_rows = stats[(stats["scope"] == "anno") & (stats["metric"] == metric)]
        n_obs_by = obs["anno_class"].value_counts()
        n_obs_by = n_obs_by[n_obs_by.index.isin(cls_rows["anno_class"])]
        w = n_obs_by / n_obs_by.sum()
        merged = cls_rows.set_index("anno_class").join(w.rename("weight"), how="inner")
        std_delta = float((merged["delta_med"] * merged["weight"]).sum())
        overall.append(dict(tag=args.tag, metric=metric, n_obs=len(obs), n_bg=len(bg),
                            raw_delta_med=raw["delta_med"], raw_cliff=raw["cliff"],
                            raw_p=raw["p"], standardized_delta_med=std_delta,
                            n_anno_classes=len(merged)))
    pd.DataFrame(overall).to_csv(out / "anno_matched_overall.tsv", sep="\t", index=False)
    print("\n".join(f"[11c] {r}" for r in overall), flush=True)
    print("[11c] done", flush=True)


if __name__ == "__main__":
    main()
