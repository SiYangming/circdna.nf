#!/usr/bin/env python3
# s05_cnv_locus.py —— 新位点的 CNV log2R 与 eccDNA CPM / 干湿 log2FC
# 输入: $OUT/region_table.tsv, data/new/DB/support_matrix.tsv（上传到 $OUT）
# 输出: $OUT/cnv_locus.tsv
import os, numpy as np, pandas as pd

OUT = os.environ.get("OUT", "/home/siyangming/PlanteccDNADB/eccDiff/work/_eccDiff_stage/enrich")
MD = "/home/siyangming/PlanteccDNADB/eccDNA_results/Oryza_sativa_longread/mosdepth/ERR11838731/ERR11838731.mosdepth.regions.bed.gz"

rt = pd.read_csv(os.path.join(OUT, "region_table.tsv"), sep="\t")
rt = rt[(rt.organelle == "nuclear") & (rt["size"] <= 1_000_000)].copy()
rt["chrom"] = rt.chrom.astype(str).str.replace("Chr", "", regex=False)
dep = pd.read_csv(MD, sep="\t", header=None, names=["chrom", "start", "end", "depth"])
dep["chrom"] = dep.chrom.astype(str).str.replace("Chr", "", regex=False)
dep = dep[dep.chrom.str.match(r"^(1|2|3|4|5|6|7|8|9|10|11|12)$")].copy()
dep["log2r"] = np.log2((dep.depth + 0.5) / (dep.groupby("chrom").depth.transform("median") + 0.5))

D = {c: g.reset_index(drop=True) for c, g in dep.groupby("chrom")}
out = []
for r in rt.itertuples():
    g = D.get(r.chrom)
    if g is None:
        out.append((r.region_id, np.nan, 0)); continue
    s, e = int(r.start), int(r.end)
    m = (g.start < e) & (g.end > s)
    if not m.any():
        out.append((r.region_id, np.nan, 0)); continue
    ov = np.minimum(g.end[m], e) - np.maximum(g.start[m], s)
    w = np.maximum(ov, 1)
    out.append((r.region_id, float(np.average(g.log2r[m], weights=w)), int(m.sum())))
cnv = pd.DataFrame(out, columns=["locus_id", "mean_log2r", "n_bin"])
cnv["cnv_like"] = (cnv.mean_log2r.abs() >= 0.5).astype(int)
cnv.to_csv(os.path.join(OUT, "cnv_locus.tsv"), sep="\t", index=False)

# CPM / 干湿 log2FC
sup = pd.read_csv(os.path.join(OUT, "support_matrix.tsv"), sep="\t", index_col=0)
lib = sup.sum(axis=0)
cpm = sup / lib * 1e6
def lfc(a, b):
    return np.log2((cpm[a].mean(axis=1) + 1) / (cpm[b].mean(axis=1) + 1))
res = pd.DataFrame({
    "locus_id": cpm.index,
    "cpm_mean": cpm.mean(axis=1),
    "lfc_Leaf": lfc(["dt4_L1","dt4_L2"], ["ct_L1","ct_L2"]),
    "lfc_Root": lfc(["dt4_R1","dt4_R2"], ["ct_R1","ct_R2"]),
})
res = res.merge(cnv, on="locus_id", how="left")
res.to_csv(os.path.join(OUT, "cnv_locus.tsv"), sep="\t", index=False)
print(f"[s05] loci={len(res)}, CNV-like={int(res.cnv_like.sum())}")
