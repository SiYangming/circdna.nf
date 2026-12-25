#!/usr/bin/env python3
"""11e_chr9_within_anno.py -- Chr9 与其它染色体在相同 Annotation 类别内比较。"""
from pathlib import Path
import pandas as pd

ROOT = Path("/home/siyangming/PlanteccDNADB/eccEvolution")
OBS = ROOT / "out/conservation/full_Oryza/Oryza_allchr_phyloP_locus_scores.tsv.gz"
OUT = ROOT / "out/conservation/diagnose_Oryza_Chr9"
OUT.mkdir(parents=True, exist_ok=True)

df = pd.read_csv(OBS, sep="\t",
                 usecols=["chrom", "Annotation", "frac_gt_0", "mean_phylop"],
                 dtype={"chrom": str, "Annotation": str})
df["anno_class"] = (df["Annotation"].str.extract(r"^([A-Za-z_]+)", expand=False)
                    .fillna("NA"))
g = (df.groupby(["anno_class", "chrom"])
     .agg(n=("frac_gt_0", "size"),
          frac_med=("frac_gt_0", "median"),
          mean_med=("mean_phylop", "median"))
     .reset_index())
rows = []
for cls, sub in g.groupby("anno_class"):
    c9 = sub[sub["chrom"] == "9"]
    other = sub[sub["chrom"] != "9"]
    if c9.empty or other.empty:
        continue
    rows.append({
        "anno_class": cls,
        "n_chr9": int(c9["n"].iloc[0]),
        "chr9_frac_med": float(c9["frac_med"].iloc[0]),
        "other_frac_med": float(other["frac_med"].median()),
        "delta_frac": float(c9["frac_med"].iloc[0] - other["frac_med"].median()),
        "chr9_mean_med": float(c9["mean_med"].iloc[0]),
        "other_mean_med": float(other["mean_med"].median()),
        "delta_mean": float(c9["mean_med"].iloc[0] - other["mean_med"].median()),
    })
out = pd.DataFrame(rows).sort_values("n_chr9", ascending=False)
out.to_csv(OUT / "chr9_within_anno.tsv", sep="\t", index=False)
print(out.to_string(index=False))
