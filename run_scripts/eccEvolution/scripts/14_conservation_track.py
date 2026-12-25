#!/usr/bin/env python3
"""10_conservation_track.py

把 PhastCons/PhyloP 逐碱基 track 打到 eccDNA 区间上。

输入：
  --loci    eccEvolution/in/ecc_loci/{genome_key}.tsv
            必需列：uid, chrom, start, end；其余列原样保留
  --track   parquet（列：Chr, Position, Score）或 bedGraph.gz
  --chrom-sizes  两列 chrom<TAB>length（可选；缺省用 track 最大坐标）

输出（--out 目录）：
  {prefix}_locus_scores.tsv.gz     每个区间的 mean / frac_ge_0.8 / frac_gt_0 等
  {prefix}_background.tsv.gz       同染色体、同长度随机区间的同样指标
  {prefix}_summary_by_source.tsv   source_type × length_bin
  {prefix}_summary_by_annotation.tsv
  {prefix}_summary_overall.tsv
  {prefix}_report.txt

坐标约定：ecc 区间 0-based half-open；parquet 默认 Position 为 1-based
（--position-base 1），bedGraph 为 0-based（--position-base 0）。
"""

from __future__ import annotations

import argparse
import gzip
import os
import re
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu

BINS = [0, 50, 100, 200, 300, 500, 750, 1000, 1500, 2000, 3000,
        5000, 7500, 10000, 20000, 50000, 100000, 1_000_000_000]
BIN_LABELS = [f"{a}-{b}" if b < 1_000_000_000 else f">={a}"
              for a, b in zip(BINS[:-1], BINS[1:])]


def log(msg: str) -> None:
    print(f"[10] {msg}", flush=True)


def read_loci(path: str, chrom: str | None, max_loci: int, seed: int,
              min_length: int = 0, max_length: int = 0) -> pd.DataFrame:
    """只读一次表；按 chrom 过滤后可随机抽样。"""
    usecols = ["uid", "chrom", "start", "end", "strand", "n_segments",
               "source_type", "Annotation", "repeat_hit", "anno_status"]
    dtypes = {"uid": str, "chrom": str, "strand": str, "n_segments": str,
              "source_type": str, "Annotation": str, "repeat_hit": str,
              "anno_status": str}
    chunks = []
    for chunk in pd.read_csv(path, sep="\t", usecols=lambda c: c in usecols,
                             dtype=dtypes, chunksize=2_000_000):
        if chrom is not None:
            chunk = chunk[chunk["chrom"].astype(str) == str(chrom)]
        if len(chunk):
            chunks.append(chunk)
    if not chunks:
        raise SystemExit(f"[ERROR] no loci left after chrom={chrom}")
    df = pd.concat(chunks, ignore_index=True)
    df = df.dropna(subset=["chrom", "start", "end"]).copy()
    df["chrom"] = df["chrom"].astype(str)
    df["start"] = df["start"].astype(np.int64)
    df["end"] = df["end"].astype(np.int64)
    length = df["end"] - df["start"]
    keep = pd.Series(True, index=df.index)
    if min_length:
        keep &= length >= min_length
    if max_length:
        keep &= length <= max_length
    df = df[keep].copy()
    if max_loci and len(df) > max_loci:
        df = df.sample(n=max_loci, random_state=seed).sort_values(
            ["chrom", "start"]).reset_index(drop=True)
    log(f"loci={len(df):,} chrom={'all' if chrom is None else chrom}")
    return df


def _find_size(ch: str, sizes: dict, default=None):
    for c in (ch, f"Chr{ch}", f"chr{ch}", str(ch).replace("Chr", "")):
        if c in sizes:
            return sizes[c]
    return default


def read_track_arrays(path: str, position_base: int, sizes: dict) -> dict:
    """流式读 .bw / bedGraph(.gz) 为每染色体 float32 数组（NaN=缺失）。"""
    p = str(path)
    low = p.lower()
    arrays = {}
    if low.endswith((".bw", ".bigwig")):
        import pyBigWig
        bw = pyBigWig.open(p)
        chrs = bw.chroms()
        for c, ln in chrs.items():
            vals = bw.values(c, 0, int(ln), numpy=True)
            arrays[c] = vals.astype(np.float32)
        bw.close()
        log(f"bw chroms={len(arrays)}")
        return arrays
    # bedGraph(.gz)：用 pandas C 解析分块读入，按染色体写入数组（避免逐行 Python 解析）
    skip_chroms = []
    n = 0
    reader = pd.read_csv(p, sep="\t", header=None,
                         names=["chrom", "s", "e", "val"], dtype={"chrom": str},
                         chunksize=5_000_000, compression="infer")
    for chunk in reader:
        if chunk["chrom"].iloc[0] in ("track", "browser", "#"):
            continue
        chunk = chunk.dropna(subset=["chrom", "s", "e", "val"])
        for ch, sub in chunk.groupby("chrom", sort=False):
            if ch not in arrays:
                ln = _find_size(ch, sizes, None)
                if ln is None:
                    arrays[ch] = None
                    skip_chroms.append(ch)
                else:
                    arrays[ch] = np.full(ln, np.nan, dtype=np.float32)
            arr = arrays[ch]
            if arr is None:
                continue
            s = sub["s"].to_numpy(np.int64) - position_base
            e = sub["e"].to_numpy(np.int64) - position_base
            v = sub["val"].to_numpy(np.float32)
            ok = (e > 0) & (s < len(arr)) & np.isfinite(v)
            s = np.clip(s[ok], 0, len(arr)); e = np.clip(e[ok], 0, len(arr)); v = v[ok]
            if not len(s):
                continue
            d = e - s
            one = d == 1
            if one.any():
                arr[s[one]] = v[one]
            for ss, ee, vv in zip(s[~one], e[~one], v[~one]):
                if ee > ss:
                    arr[ss:ee] = vv
            n += len(s)
        if n and n // 50_000_000 != (n - len(chunk)) // 50_000_000:
            log(f"track segments={n:,}")
    log(f"track segments={n:,} chroms={len(arrays)} skipped={skip_chroms}")
    return arrays


def read_track(path: str, position_base: int, only_chrom: str | None = None) -> pd.DataFrame:
    """读 parquet 或 bedGraph.gz，返回 Chr/Position(0-based)/Score。"""
    p = str(path)
    if p.endswith(".parquet"):
        filters = [("Chr", "==", only_chrom)] if only_chrom else None
        df = pd.read_parquet(p, columns=["Chr", "Position", "Score"], filters=filters)
        df["Chr"] = df["Chr"].astype(str)
        df["Position"] = df["Position"].astype(np.int64) - position_base
    else:
        op = gzip.open if p.endswith(".gz") else open
        rows = []
        with op(p, "rt") as fh:
            for line in fh:
                if not line.strip() or line.startswith(("#", "track", "browser")):
                    continue
                c = line.rstrip("\n").split("\t")
                if len(c) < 4:
                    continue
                rows.append((c[0], int(c[1]) - position_base, float(c[3])))
        df = pd.DataFrame(rows, columns=["Chr", "Position", "Score"])
    df = df[df["Position"] >= 0]
    log(f"track rows={len(df):,}  chroms={df['Chr'].nunique()}")
    return df


def build_chrom_map(loci_chroms, track_chroms):
    mapping = {}
    for c in loci_chroms:
        c = str(c)
        for cand in (c, f"Chr{c}", f"chr{c}", c.replace("Chr", "")):
            if cand in track_chroms:
                mapping[c] = cand
                break
    return mapping


def cumulative(arr: np.ndarray, score_type: str):
    ok = ~np.isnan(arr)
    x = np.where(ok, arr, 0.0).astype(np.float32)
    cs = np.concatenate(([0.0], np.cumsum(x, dtype=np.float64)))
    cn = np.concatenate(([0], np.cumsum(ok, dtype=np.int64)))
    out = {"ok": ok, "x": x, "cs": cs, "cn": cn}
    if score_type == "phastcons":
        out["c_hi"] = np.concatenate(([0], np.cumsum((x >= 0.8) & ok, dtype=np.int64)))
        out["c_mid"] = np.concatenate(([0], np.cumsum((x >= 0.5) & ok, dtype=np.int64)))
    elif score_type == "gerp":
        out["c_pos"] = np.concatenate(([0], np.cumsum((x > 0) & ok, dtype=np.int64)))
    else:
        out["c_pos"] = np.concatenate(([0], np.cumsum((x > 0) & ok, dtype=np.int64)))
        out["c_gt1"] = np.concatenate(([0], np.cumsum((x > 1) & ok, dtype=np.int64)))
        out["c_neg"] = np.concatenate(([0], np.cumsum((x < 0) & ok, dtype=np.int64)))
    return out


def add_metrics(df: pd.DataFrame, cums: dict, length: int, score_type: str,
                prefix: str = "") -> pd.DataFrame:
    s = np.clip(df["start"].to_numpy(np.int64), 0, length)
    e = np.clip(df["end"].to_numpy(np.int64), 0, length)
    n = cums["cn"][e] - cums["cn"][s]
    denom = np.maximum(n, 1)
    mean = np.where(n > 0, (cums["cs"][e] - cums["cs"][s]) / denom, np.nan)
    out = pd.DataFrame({
        f"{prefix}length": e - s,
        f"{prefix}n_scored": n,
        f"{prefix}covered_frac": np.where(e - s > 0, n / np.maximum(e - s, 1), np.nan),
    }, index=df.index)
    if score_type == "phastcons":
        out[f"{prefix}mean_phastcons"] = mean
        out[f"{prefix}frac_ge_0.8"] = np.where(
            n > 0, (cums["c_hi"][e] - cums["c_hi"][s]) / denom, np.nan)
        out[f"{prefix}frac_ge_0.5"] = np.where(
            n > 0, (cums["c_mid"][e] - cums["c_mid"][s]) / denom, np.nan)
    elif score_type == "gerp":
        out[f"{prefix}mean_gerp"] = mean
        out[f"{prefix}frac_gt_0"] = np.where(
            n > 0, (cums["c_pos"][e] - cums["c_pos"][s]) / denom, np.nan)
    else:
        out[f"{prefix}mean_phylop"] = mean
        out[f"{prefix}frac_gt_0"] = np.where(
            n > 0, (cums["c_pos"][e] - cums["c_pos"][s]) / denom, np.nan)
        out[f"{prefix}frac_gt_1"] = np.where(
            n > 0, (cums["c_gt1"][e] - cums["c_gt1"][s]) / denom, np.nan)
        out[f"{prefix}frac_lt_0"] = np.where(
            n > 0, (cums["c_neg"][e] - cums["c_neg"][s]) / denom, np.nan)
    return out


def bins_of(lengths: pd.Series) -> pd.Series:
    return pd.cut(lengths, bins=BINS, right=False, labels=BIN_LABELS).astype(str)


def summarize(df: pd.DataFrame, score_type: str, by: list[str]) -> pd.DataFrame:
    if score_type == "phastcons":
        metric, frac = "mean_phastcons", "frac_ge_0.8"
    elif score_type == "gerp":
        metric, frac = "mean_gerp", "frac_gt_0"
    else:
        metric, frac = "mean_phylop", "frac_gt_0"
    g = df.groupby(by, observed=True)
    out = g.agg(
        n=("uid", "size"),
        n_scored_median=("n_scored", "median"),
        covered_frac_median=("covered_frac", "median"),
        mean_median=(metric, "median"),
        frac_median=(frac, "median"),
    ).reset_index()
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--loci", required=True)
    ap.add_argument("--track", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--prefix", default=None)
    ap.add_argument("--chrom", default=None, help="只跑一条染色体，如 1")
    ap.add_argument("--track-chrom", default=None, help="track 里的染色体名，如 Chr1；配合 --chrom 可只读一条")
    ap.add_argument("--max-loci", type=int, default=0, help="随机抽样上限，0=全部")
    ap.add_argument("--min-length", type=int, default=0, help="最短区间，0=不限")
    ap.add_argument("--max-length", type=int, default=0, help="最长区间，0=不限")
    ap.add_argument("--background-n", type=int, default=0, help="背景区间数，0=不做")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--score-type", choices=["auto", "phastcons", "phylop", "gerp"], default="auto")
    ap.add_argument("--position-base", type=int, choices=[0, 1], default=1,
                    help="track 坐标基准：parquet 默认 1，bedGraph 用 0")
    ap.add_argument("--chrom-sizes", default=None)
    args = ap.parse_args()

    outdir = Path(args.out)
    outdir.mkdir(parents=True, exist_ok=True)
    prefix = args.prefix or Path(args.track).name.split(".")[0]
    score_type = args.score_type
    if score_type == "auto":
        low = args.track.lower()
        score_type = ("phastcons" if "phast" in low else
                      ("gerp" if "gerp" in low else "phylop"))
    log(f"score_type={score_type} out={outdir}")

    sizes = {}
    if args.chrom_sizes:
        for line in open(args.chrom_sizes):
            c = line.rstrip("\n").split("\t")
            if len(c) >= 2:
                sizes[c[0]] = int(c[1])

    loci = read_loci(args.loci, args.chrom, args.max_loci, args.seed,
                     args.min_length, args.max_length)
    low_track = str(args.track).lower()
    track_arrays = None
    if low_track.endswith((".bw", ".bigwig")) or (sizes and not low_track.endswith(".parquet")):
        track_arrays = read_track_arrays(args.track, args.position_base, sizes)
        track_chroms = set(track_arrays.keys())
    else:
        track = read_track(args.track, args.position_base, args.track_chrom)
        track_chroms = set(track["Chr"].unique())
    cmap = build_chrom_map(loci["chrom"].unique(), track_chroms)
    log(f"chrom map: {cmap}")
    if not cmap:
        raise SystemExit("[ERROR] no loci chromosome matches track")

    if score_type == "phastcons":
        metric_cols = ["mean_phastcons", "frac_ge_0.8", "frac_ge_0.5"]
        frac_col = "frac_ge_0.8"
    elif score_type == "gerp":
        metric_cols = ["mean_gerp", "frac_gt_0"]
        frac_col = "frac_gt_0"
    else:
        metric_cols = ["mean_phylop", "frac_gt_0", "frac_gt_1", "frac_lt_0"]
        frac_col = "frac_gt_0"

    obs_parts, bg_parts, overall = [], [], []
    rng = np.random.default_rng(args.seed)

    for chrom, sub in loci.groupby("chrom", sort=False):
        tchrom = cmap.get(str(chrom))
        if tchrom is None:
            log(f"skip chrom {chrom}: no track")
            continue
        tsub = None
        if track_arrays is not None:
            src = track_arrays.get(tchrom)
            if src is None or len(src) == 0:
                continue
            length = _find_size(str(chrom), sizes, len(src))
            length = max(length, len(src), int(sub["end"].max()) + 1)
            arr = np.full(length, np.nan, dtype=np.float32)
            n = min(length, len(src))
            arr[:n] = src[:n]
        else:
            tsub = track[track["Chr"] == tchrom]
            if tsub.empty:
                continue
            length = sizes.get(str(chrom), sizes.get(tchrom, int(tsub["Position"].max()) + 1))
            length = max(length, int(sub["end"].max()) + 1)
            arr = np.full(length, np.nan, dtype=np.float32)
            pos = tsub["Position"].to_numpy(np.int64)
            keep = (pos >= 0) & (pos < length)
            arr[pos[keep]] = tsub["Score"].to_numpy(np.float32)[keep]
        cums = cumulative(arr, score_type)

        obs = pd.concat([sub.reset_index(drop=True),
                         add_metrics(sub.reset_index(drop=True), cums, length,
                                     score_type)], axis=1)
        obs_parts.append(obs)

        # 同染色体、同长度随机背景（按观测区间有放回抽样长度）
        if args.background_n > 0:
            n_bg = min(args.background_n, len(sub))
            pick = rng.integers(0, len(sub), size=n_bg)
            bg = sub.iloc[pick].reset_index(drop=True).copy()
            lengths_bg = (bg["end"] - bg["start"]).to_numpy()
            max_start = np.maximum(length - lengths_bg, 1)
            bg["start"] = rng.integers(0, max_start)
            bg["end"] = bg["start"] + lengths_bg
            bg["uid"] = "BG"
            bg["source_type"] = "background"
            bg = pd.concat([bg, add_metrics(bg, cums, length, score_type)], axis=1)
            bg_parts.append(bg)

        # 总体覆盖情况
        overall.append({
            "chrom": chrom, "n_loci": len(sub), "chrom_len": length,
            "n_scored_median": float(np.nanmedian(obs["n_scored"])),
            "covered_frac_median": float(np.nanmedian(obs["covered_frac"])),
            "mean_median": float(np.nanmedian(obs[metric_cols[0]])),
            "frac_median": float(np.nanmedian(obs[frac_col])),
        })
        log(f"{chrom}: loci={len(sub):,} covered_median={overall[-1]['covered_frac_median']:.3f} "
            f"mean_median={overall[-1]['mean_median']:.3f} frac_median={overall[-1]['frac_median']:.3f}")

    if not obs_parts:
        raise SystemExit("[ERROR] nothing scored")

    obs_all = pd.concat(obs_parts, ignore_index=True)
    obs_all["length_bin"] = bins_of(obs_all["length"])
    obs_all["anno_class"] = (obs_all["Annotation"].astype(str)
                             .str.extract(r"^([A-Za-z_]+)", expand=False).fillna("NA"))
    ns = obs_all["n_segments"].astype(str)
    obs_all["n_segments_cat"] = np.where(ns.isin(["1", "2"]), ns, ">=3/NA")

    obs_path = outdir / f"{prefix}_locus_scores.tsv.gz"
    obs_all.to_csv(obs_path, sep="\t", index=False, compression="gzip")
    log(f"wrote {obs_path} rows={len(obs_all):,}")

    summary_src = summarize(obs_all, score_type, ["source_type", "length_bin"])
    summary_src.to_csv(outdir / f"{prefix}_summary_by_source.tsv", sep="\t", index=False)
    summary_anno = summarize(obs_all, score_type, ["anno_class", "length_bin"])
    summary_anno.to_csv(outdir / f"{prefix}_summary_by_annotation.tsv", sep="\t", index=False)

    overall_df = pd.DataFrame(overall)
    overall_df.to_csv(outdir / f"{prefix}_summary_overall.tsv", sep="\t", index=False)

    report = []
    report.append(f"track={args.track}")
    report.append(f"score_type={score_type}")
    report.append(f"loci={len(obs_all):,}")
    report.append(f"median covered_frac={np.nanmedian(obs_all['covered_frac']):.4f}")
    report.append(f"median {metric_cols[0]}={np.nanmedian(obs_all[metric_cols[0]]):.4f}")
    report.append(f"median {frac_col}={np.nanmedian(obs_all[frac_col]):.4f}")

    if bg_parts:
        bg_all = pd.concat(bg_parts, ignore_index=True)
        bg_all["length_bin"] = bins_of(bg_all["length"])
        bg_all["anno_class"] = "background"
        bg_path = outdir / f"{prefix}_background.tsv.gz"
        bg_all.to_csv(bg_path, sep="\t", index=False, compression="gzip")
        report.append(f"background_n={len(bg_all):,}")
        report.append(f"background median {metric_cols[0]}={np.nanmedian(bg_all[metric_cols[0]]):.4f}")
        report.append(f"background median {frac_col}={np.nanmedian(bg_all[frac_col]):.4f}")
        for src, sub in obs_all.groupby("source_type"):
            a = sub[frac_col].dropna().to_numpy()
            b = bg_all[frac_col].dropna().to_numpy()
            if len(a) > 10 and len(b) > 10:
                p = mannwhitneyu(a, b, alternative="two-sided").pvalue
                report.append(
                    f"{src}: n={len(a):,} median={np.median(a):.4f} "
                    f"bg_median={np.median(b):.4f} delta={np.median(a)-np.median(b):+.4f} p={p:.3e}")
        bg_all.groupby("length_bin", observed=True).agg(
            n=("uid", "size"),
            mean_median=(metric_cols[0], "median"),
            frac_median=(frac_col, "median"),
        ).reset_index().to_csv(outdir / f"{prefix}_summary_background.tsv", sep="\t", index=False)

    (outdir / f"{prefix}_report.txt").write_text("\n".join(report) + "\n")
    print("\n".join(report))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
