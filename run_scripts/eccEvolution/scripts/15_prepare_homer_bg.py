#!/usr/bin/env python3
"""11a_prepare_homer_bg.py

把 10_conservation_track.py 产生的 background 表转成 BED6，供 HOMER
annotatePeaks.pl 重新打注释。bg_id 用行号编码，HOMER 输出的 PeakID 可回连。

用法：
  python 11a_prepare_homer_bg.py --bg <background.tsv.gz> \
      --sizes <chrom_sizes.tsv> --outdir <dir>
输出：
  <outdir>/bg.bed
  <outdir>/bg_ids.tsv.gz   (bg_id, row_index)
"""
import argparse
import gzip
from pathlib import Path

import pandas as pd


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--bg", required=True)
    ap.add_argument("--sizes", required=True)
    ap.add_argument("--outdir", required=True)
    args = ap.parse_args()

    out = Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)
    sizes = {}
    for line in open(args.sizes):
        c = line.rstrip("\n").split("\t")
        if len(c) >= 2:
            sizes[c[0]] = int(c[1])

    df = pd.read_csv(args.bg, sep="\t", usecols=["chrom", "start", "end", "strand"],
                     dtype={"chrom": str, "strand": str})
    n_total = len(df)
    df["row_index"] = range(n_total)
    df["bg_id"] = [f"BG{i:08d}" for i in df["row_index"]]
    size = df["chrom"].map(sizes)
    bad = size.isna() | (df["end"] > size) | (df["start"] < 0) | (df["end"] <= df["start"])
    n_bad = int(bad.sum())
    df = df[~bad].copy()

    bed = pd.DataFrame({
        "chrom": df["chrom"],
        "start": df["start"].astype(int),
        "end": df["end"].astype(int),
        "name": df["bg_id"],
        "score": 0,
        "strand": df["strand"].fillna("."),
    }).sort_values(["chrom", "start", "end"])
    bed.to_csv(out / "bg.bed", sep="\t", header=False, index=False)
    df[["bg_id", "row_index"]].to_csv(out / "bg_ids.tsv.gz", sep="\t", index=False,
                                      compression="gzip")
    print(f"[11a] {args.bg}: total={n_total:,} kept={len(df):,} bad={n_bad:,} "
          f"-> {out/'bg.bed'}", flush=True)


if __name__ == "__main__":
    main()
