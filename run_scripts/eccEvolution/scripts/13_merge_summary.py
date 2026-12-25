#!/usr/bin/env python3
"""08_merge_summary.py -- 回并主表与汇总（文档第五节 6.1/6.2）

主表 out/{genome_key}_evolution.tsv.gz：
  genome_key uid chrom start end strand ecc_class conservation_class
  n_species_support supporting_species nearest_gene orthogroup te_class te_family subgenome

汇总：
  out/summary_conservation.tsv        各物种 conserved / species_specific / NA 数量与比例
  out/orthogroup_ecc_recurrence.tsv   orthogroup 复现度 + 基因水平 Fisher 富集
  out/synteny_pairs.tsv               由 03 写
"""
from __future__ import annotations

import argparse
import glob
import gzip
import os
import re
from collections import defaultdict

import pandas as pd
import numpy as np
from scipy.stats import hypergeom

# 蛋白组头里可能带 mRNA:/transcript:/rna- 等前缀，注释里的 ID 不带；
# orthogroup 的基因名来自蛋白组，Nearest_PromoterID 来自注释，两边都要规范化后再连。
PREFIXES = ("mrna:", "transcript:", "rna-", "gene-", "mrna-", "cds-")


def _evo_paths():
    import os
    from pathlib import Path
    d = Path(__file__).resolve().parent
    for _ in range(10):
        if (d / "03 整合草稿").is_dir() and (d / "00_theme.R").exists():
            break
        nd = d.parent
        if nd == d:
            break
        d = nd
    root = d / "02 萃取" / "eccEvolution"
    if not root.is_dir():
        root = Path("/home/siyangming/PlanteccDNADB/eccEvolution")
    root = Path(os.environ.get("ECCEVO_ROOT", str(root)))
    fig = root / "out"
    return root, fig


_ROOT, _FIG = _evo_paths()

def norm_id(x) -> str:
    y = str(x).strip()
    low = y.lower()
    for p in PREFIXES:
        if low.startswith(p):
            y = y[len(p):]
            low = y.lower()
    return y


def base_id(x) -> str:
    """去掉转录本版本后缀（AT1G21640.1 -> AT1G21640）。
    注释给的是基因级 ID、OrthoFinder 用转录本级 ID，靠这一步回退匹配。"""
    y = norm_id(x)
    m = re.match(r"^(.*?)\.\d+$", y)
    return m.group(1) if m else y


def read_orthogroups(path: str):
    """返回 (og 表, 物种->基因->orthogroup, orthogroup->物种集合, orthogroup->基因数, 总基因数)"""
    og = pd.read_csv(path, sep="\t")
    # OrthoFinder 的列名来自 FASTA 文件名（X.pep.fa -> X.pep），这里还原成 species_dir
    cols = [c for c in og.columns if c != "Orthogroup"]
    rename = {c: (c[:-4] if c.endswith(".pep") else c) for c in cols}
    og = og.rename(columns=rename)
    cols = [rename.get(c, c) for c in cols]
    gene2og: dict[str, dict[str, str]] = defaultdict(dict)
    og_species: dict[str, set] = defaultdict(set)
    og_genes: dict[str, int] = defaultdict(int)
    total = 0
    for _, row in og.iterrows():
        og_id = row["Orthogroup"]
        for sp in cols:
            cell = row[sp]
            if not isinstance(cell, str) or not cell:
                continue
            genes = [g.strip() for g in cell.split(",") if g.strip()]
            og_species[og_id].add(sp)
            og_genes[og_id] += len(genes)
            total += len(genes)
            for g in genes:
                gid = norm_id(g)
                gene2og[sp][gid] = og_id
                gene2og[sp].setdefault(base_id(gid), og_id)
    return og, gene2og, og_species, og_genes, total


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(_ROOT))
    args = ap.parse_args()
    root = args.root

    smap = pd.read_csv(os.path.join(root, "config", "species_map.tsv"), sep="\t")
    sp_of_key = dict(zip(smap["genome_key"], smap["species_dir"]))
    keys = [k for k in smap["genome_key"] if os.path.exists(
        os.path.join(root, "in", "ecc_loci", f"{k}.tsv"))]

    # ---- OrthoFinder 结果 ----
    res = [d for d in sorted(glob.glob(os.path.join(root, "work", "orthofinder", "Results_*")))
           if os.path.exists(os.path.join(d, "Orthogroups", "Orthogroups.tsv"))]
    gene2og, og_species, og_genes, total_genes = {}, {}, {}, 0
    if res:
        _, gene2og, og_species, og_genes, total_genes = read_orthogroups(
            os.path.join(res[-1], "Orthogroups", "Orthogroups.tsv"))

    # ---- TE 结果 ----
    te_of_key = {}
    for k in keys:
        p = os.path.join(root, "work", "te_intersect", k, "hits.tsv.gz")
        if os.path.exists(p):
            df = pd.read_csv(p, sep="\t", header=None,
                             names=["chrom", "start", "end", "uid", "te_class", "te_family", "ov"],
                             dtype={"uid": str})
            te_of_key[k] = df.set_index("uid")[["te_class", "te_family"]]

    # ---- 小麦亚基因组 ----
    def subgenome(chrom: str) -> str:
        m = re.search(r"([ABD])$", str(chrom))
        return m.group(1) if m else "NA"

    summary_rows = []
    og_loci_ecc = defaultdict(int)                    # orthogroup -> 关联位点数
    og_gene_set = defaultdict(set)                    # orthogroup -> {(genome_key, gene_id)}
    total_gene_ecc = total_gene = 0

    for k in keys:
        loci = pd.read_csv(os.path.join(root, "in", "ecc_loci", f"{k}.tsv"), sep="\t",
                           dtype={"chrom": str, "uid": str, "Nearest_PromoterID": str})
        cons_p = os.path.join(_FIG, f"{k}_conservation.tsv")
        if os.path.exists(cons_p):
            # keep_default_na=False：否则字符串 "NA"（无支持）会被 pandas 读成 NaN，
            # 汇总时 n_NA 恒为 0，与文档「NA 表示无数据」的约定冲突
            cons = pd.read_csv(cons_p, sep="\t", dtype={"uid": str}, keep_default_na=False)
            loci = loci.merge(cons, on="uid", how="left")
        else:
            loci["n_species_support"] = 0
            loci["supporting_species"] = "NA"
            loci["conservation_class"] = "NA"

        sp = sp_of_key.get(k)
        g2og = gene2og.get(sp, {})
        loci["orthogroup"] = loci["Nearest_PromoterID"].map(
            lambda g: g2og.get(norm_id(g)) or g2og.get(base_id(g), "NA"))
        loci["nearest_gene"] = loci["Nearest_PromoterID"]

        if k in te_of_key:
            te = te_of_key[k]
            loci = loci.join(te, on="uid")
            loci[["te_class", "te_family"]] = loci[["te_class", "te_family"]].fillna("NA")
        else:
            loci["te_class"] = "NA"
            loci["te_family"] = "NA"

        loci["subgenome"] = [subgenome(c) if k == "Triticum_aestivum" else "NA" for c in loci["chrom"]]
        loci["ecc_class"] = "NA"  # 来自 eccATAC 阶段 A，本轮未带入

        out_cols = ["genome_key", "uid", "chrom", "start", "end", "strand", "ecc_class",
                    "conservation_class", "n_species_support", "supporting_species",
                    "nearest_gene", "orthogroup", "te_class", "te_family", "subgenome"]
        loci[out_cols].to_csv(os.path.join(_FIG, f"{k}_evolution.tsv.gz"),
                              sep="\t", index=False, compression="gzip")

        vc = loci["conservation_class"].value_counts().to_dict()
        n = len(loci)
        summary_rows.append((k, n, vc.get("conserved", 0), vc.get("species_specific", 0),
                             vc.get("NA", 0),
                             vc.get("conserved", 0) / n if n else 0,
                             vc.get("species_specific", 0) / n if n else 0))

        # 位点数按 orthogroup 累计；基因水平检验用下面的 og_gene_set（去重基因）
        sub = loci.loc[loci["orthogroup"] != "NA"]
        for og_id, c in sub.groupby("orthogroup").size().items():
            og_loci_ecc[og_id] += int(c)
        # 检验单元是“基因”而非“位点”：同一个基因附近的多个 ecc 位点只计 1 次，
        # 否则 n_ecc 会超过 OG 内基因数，2x2 表退化成无效值（odds 全为 0）。
        hit = loci.loc[loci["orthogroup"] != "NA", ["orthogroup", "nearest_gene"]]
        for og_id, sub in hit.groupby("orthogroup", sort=False):
            og_gene_set[og_id].update(f"{k}:{base_id(g)}" for g in sub["nearest_gene"])
    total_ecc_genes = sum(len(s) for s in og_gene_set.values())

    pd.DataFrame(summary_rows, columns=["genome_key", "n_loci", "n_conserved",
                                        "n_species_specific", "n_NA",
                                        "frac_conserved", "frac_species_specific"]).to_csv(
        os.path.join(_FIG, "summary_conservation.tsv"), sep="\t", index=False)

    # ---- orthogroup 复现度与富集（基因水平单侧超几何检验，Bonferroni 校正）----
    if og_species:
        rows = []
        for og_id, sps in og_species.items():
            rows.append((og_id, len(sps), int(og_loci_ecc.get(og_id, 0)),
                         int(og_genes.get(og_id, 0)), len(og_gene_set.get(og_id, ()))))
        df = pd.DataFrame(rows, columns=["orthogroup", "n_species_total",
                                         "n_ecc_loci", "n_genes_in_og", "n_ecc_genes"])
        df["has_ecc_gene"] = df["n_ecc_genes"] > 0
        # 5.4 万个 OG 逐个调用 scipy.stats.fisher_exact 在总基因数很大时，精确检验的大整数
        # 运算会卡死数十分钟以上；改为等价的单侧超几何检验（P(X >= a)），对全部 OG 向量化。
        a = df["n_ecc_genes"].to_numpy(dtype=float)                # OG 内 ecc 关联基因
        og_size = df["n_genes_in_og"].to_numpy(dtype=float)
        b = np.clip(og_size - a, 0, None)                          # OG 内非 ecc 基因
        c = np.clip(total_ecc_genes - a, 0, None)                  # OG 外 ecc 关联基因
        d = np.clip(total_genes - og_size - c, 0, None)            # OG 外其余基因
        N, K, n = a + b + c + d, a + c, a + b
        with np.errstate(divide="ignore", invalid="ignore"):
            odds = (a * d) / (b * c)
        odds = np.where(np.isfinite(odds), odds, np.where(a * d > 0, np.inf, 0.0))
        keep = (N > 0) & (K > 0) & (n > 0) & (a > 0)
        pvals = np.ones(len(df))
        pvals[keep] = hypergeom.sf(a[keep] - 1, N[keep], K[keep], n[keep])
        df["odds_ratio"] = odds
        df["p_value"] = pvals
        df["p_adj"] = np.clip(pvals * len(df), 0, 1)
        df.sort_values(["n_ecc_genes", "odds_ratio"], ascending=False).to_csv(
            os.path.join(_FIG, "orthogroup_ecc_recurrence.tsv"), sep="\t", index=False)
    else:
        print("[08][WARN] 未找到 OrthoFinder 结果，orthogroup 列记 NA")

    print(pd.read_csv(os.path.join(_FIG, "summary_conservation.tsv"), sep="\t").to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
