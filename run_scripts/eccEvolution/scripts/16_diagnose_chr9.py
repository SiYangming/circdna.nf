#!/usr/bin/env python3
"""11b_diagnose_chr9.py -- 诊断 Oryza Chr9 的 PhyloP 异常。

输出到 out/conservation/diagnose_Oryza_Chr9/：
  chrom_compare.tsv       每个染色体的 observed/background 中位数与差值
  chrom_source_pct.tsv    每个染色体的 source_type 组成
  chrom_anno_pct.tsv      每个染色体的 Annotation 类别组成
  track_stats.tsv         track 每个染色体的 Score 分布与覆盖
  summary.txt
"""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path("/home/siyangming/PlanteccDNADB/eccEvolution")
OBS = ROOT / "out/conservation/full_Oryza/Oryza_allchr_phyloP_locus_scores.tsv.gz"
BG = ROOT / "out/conservation/full_Oryza/Oryza_allchr_phyloP_background.tsv.gz"
TRACK = ROOT / "in/tracks/Osj_PhyloP_1based.parquet"
SIZES = ROOT / "work/chrom_sizes/Oryza_sativa.sizes"
OUT = ROOT / "out/conservation/diagnose_Oryza_Chr9"
OUT.mkdir(parents=True, exist_ok=True)


def main():
    sizes = {}
    for line in open(SIZES):
        c = line.rstrip("\n").split("\t")
        if len(c) >= 2:
            sizes[c[0]] = int(c[1])

    bg = pd.read_csv(BG, sep="\t", usecols=["chrom", "frac_gt_0", "mean_phylop"],
                     dtype={"chrom": str})
    bg_g = bg.groupby("chrom").agg(
        bg_n=("frac_gt_0", "size"),
        bg_frac_med=("frac_gt_0", "median"),
        bg_mean_med=("mean_phylop", "median"),
    )

    obs = pd.read_csv(OBS, sep="\t",
                      usecols=["chrom", "source_type", "Annotation", "length",
                               "n_segments", "n_scored", "frac_gt_0", "mean_phylop"],
                      dtype={"chrom": str, "source_type": str, "Annotation": str})
    obs["anno_class"] = (obs["Annotation"].astype(str)
                         .str.extract(r"^([A-Za-z_]+)", expand=False).fillna("NA"))
    obs_g = obs.groupby("chrom").agg(
        n=("frac_gt_0", "size"),
        obs_frac_med=("frac_gt_0", "median"),
        obs_mean_med=("mean_phylop", "median"),
        len_med=("length", "median"),
        n_scored_med=("n_scored", "median"),
    )
    cmp = obs_g.join(bg_g)
    cmp["delta_frac"] = cmp["obs_frac_med"] - cmp["bg_frac_med"]
    cmp["delta_mean"] = cmp["obs_mean_med"] - cmp["bg_mean_med"]
    cmp = cmp.reset_index()
    cmp.to_csv(OUT / "chrom_compare.tsv", sep="\t", index=False)

    src = pd.crosstab(obs["chrom"], obs["source_type"], normalize="index")
    src.to_csv(OUT / "chrom_source_pct.tsv", sep="\t")
    anno = pd.crosstab(obs["chrom"], obs["anno_class"], normalize="index")
    anno.to_csv(OUT / "chrom_anno_pct.tsv", sep="\t")

    # track per-chrom stats
    rows = []
    for c in [str(i) for i in range(1, 13)]:
        t = pd.read_parquet(TRACK, columns=["Position", "Score"],
                            filters=[("Chr", "==", f"Chr{c}")])
        s = t["Score"].to_numpy()
        rows.append({
            "chrom": c,
            "track_rows": len(t),
            "chrom_len": sizes.get(c, np.nan),
            "pos_min": int(t["Position"].min()),
            "pos_max": int(t["Position"].max()),
            "coverage": len(t) / sizes[c] if c in sizes else np.nan,
            "score_mean": float(np.mean(s)),
            "score_median": float(np.median(s)),
            "score_q10": float(np.quantile(s, 0.10)),
            "score_q90": float(np.quantile(s, 0.90)),
            "frac_gt_0": float(np.mean(s > 0)),
        })
        print(f"[11b] track Chr{c}: rows={len(t):,} median={np.median(s):.3f} "
              f"mean={np.mean(s):.3f} frac>0={np.mean(s > 0):.3f}", flush=True)
    tstats = pd.DataFrame(rows)
    tstats.to_csv(OUT / "track_stats.tsv", sep="\t", index=False)

    # compositions for Chr9 vs others
    lines = []
    lines.append("=== chrom_compare ===")
    lines.append(cmp.to_string(index=False))
    lines.append("\n=== track_stats ===")
    lines.append(tstats.to_string(index=False))
    lines.append("\n=== Chr9 source composition ===")
    lines.append(src.loc["9"].sort_values(ascending=False).to_string())
    lines.append("\n=== other chrom source composition (mean) ===")
    lines.append(src.drop(index="9").mean().sort_values(ascending=False).to_string())
    lines.append("\n=== Chr9 annotation composition ===")
    lines.append(anno.loc["9"].sort_values(ascending=False).to_string())
    lines.append("\n=== other chrom annotation composition (mean) ===")
    lines.append(anno.drop(index="9").mean().sort_values(ascending=False).to_string())
    (OUT / "summary.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
