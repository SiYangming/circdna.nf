#!/usr/bin/env python3
"""25_orthogroup_query_table.py -- 生成给网站/服务器查询用的 orthogroup 总表

合并以下指标（全部 53,713 个 orthogroup 一行一条）：
  out/orthogroup_ecc_recurrence.tsv                  复现度 + 基因水平富集（超几何 + Bonferroni）
  work/orthofinder/Results_*/Orthogroups/Orthogroups.GeneCount.tsv        每物种基因数
  work/orthofinder/Results_*/Comparative_Genomics_Statistics/
      Duplications_per_Orthogroup.tsv                拷贝数重复指标
  out/{genome_key}_evolution.tsv.gz                  各物种 ecc 位点数 / ecc 关联基因数
  work/anno/*                                        全 OG 的 symbol / description
输出：
  out/orthogroup_query_table.tsv
"""
from __future__ import annotations

import argparse
import glob
import importlib.util
import os
import re
from collections import Counter, defaultdict

import numpy as np
import pandas as pd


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

PREFIXES = ("mrna:", "transcript:", "rna-", "gene-", "mrna-", "cds-")
PRIORITY = [
    "Arabidopsis_thaliana", "Oryza_sativa", "Solanum_lycopersicum",
    "Triticum_aestivum", "Beta_vulgaris", "Daucus_carota", "Nicotiana_benthamiana",
    "Lycium_ruthenicum", "Helianthus_annuus", "Artemisia_annua", "Cynodon_dactylon",
    "Cryptomeria_japonica", "Alopecurus_myosuroides",
]


def norm_id(x) -> str:
    y = str(x).strip()
    low = y.lower()
    for p in PREFIXES:
        if low.startswith(p):
            y = y[len(p):]
            low = y.lower()
    return y


def base_id(x) -> str:
    y = norm_id(x)
    m = re.match(r"^(.*?)\.\d+$", y)
    return m.group(1) if m else y


def load_anno21():
    """复用 21_annotate_orthogroups.py 的 GTF/GFF 解析函数。"""
    p = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                     "21_annotate_orthogroups.py")
    spec = importlib.util.spec_from_file_location("anno21", p)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(_ROOT))
    args = ap.parse_args()
    root = args.root
    fig = str(_FIG)

    rec = pd.read_csv(os.path.join(fig, "orthogroup_ecc_recurrence.tsv"),
                      sep="\t", dtype={"orthogroup": str})
    rec["has_ecc_gene"] = rec["has_ecc_gene"].astype(str).isin(["True", "TRUE", "true"])
    og_order = rec["orthogroup"].tolist()

    res = sorted(glob.glob(os.path.join(root, "work", "orthofinder", "Results_*")))[-1]
    og_dir = os.path.join(res, "Orthogroups")
    cg_dir = os.path.join(res, "Comparative_Genomics_Statistics")

    # ---- 1) 每物种基因数 ----
    gc = pd.read_csv(os.path.join(og_dir, "Orthogroups.GeneCount.tsv"), sep="\t",
                     dtype={"Orthogroup": str}, low_memory=False)
    sp_cols = {}
    for c in gc.columns:
        if c in ("Orthogroup", "Total"):
            continue
        sp_cols[c[:-4] if c.endswith(".pep") else c] = c
    species = list(sp_cols.keys())
    gc = gc.set_index("Orthogroup").reindex(og_order)
    gene_mat = gc[list(sp_cols.values())].fillna(0).astype(int)
    gene_mat.columns = species

    # 一致性核对：n_species_total / n_genes_in_og
    chk_sp = (gene_mat > 0).sum(axis=1).to_numpy()
    mismatch_sp = int((chk_sp != rec["n_species_total"].to_numpy()).sum())
    mismatch_gn = int((gene_mat.sum(axis=1).to_numpy() != rec["n_genes_in_og"].to_numpy()).sum())
    if mismatch_sp or mismatch_gn:
        print(f"[25][WARN] GeneCount 与 recurrence 不一致：物种数 {mismatch_sp}，基因数 {mismatch_gn}")

    # ---- 2) 重复基因（Duplications_per_Orthogroup）----
    dup_p = os.path.join(cg_dir, "Duplications_per_Orthogroup.tsv")
    dup = pd.read_csv(dup_p, sep="\t", dtype={"Orthogroup": str})
    dup = dup.set_index("Orthogroup").reindex(og_order)
    dup_all = dup["Duplications (all)"].fillna(0).astype(int)
    dup_50 = dup["Duplications (50% support)"].fillna(0).astype(int)

    # ---- 3) 每物种 ecc 位点数与 ecc 关联基因数 ----
    ecc_loci_sp = {sp: defaultdict(int) for sp in species}
    ecc_gene_pairs = {sp: set() for sp in species}   # 全局去重 (orthogroup, base_id)
    for sp in species:
        p = os.path.join(fig, f"{sp}_evolution.tsv.gz")
        if not os.path.exists(p):
            print(f"[25][WARN] 缺 {p}，该物种 ecc 指标记 0")
            continue
        for chunk in pd.read_csv(p, sep="\t", compression="infer",
                                 usecols=["orthogroup", "nearest_gene"],
                                 dtype=str, keep_default_na=False,
                                 chunksize=1_000_000):
            chunk = chunk[chunk["orthogroup"].ne("NA") & chunk["orthogroup"].ne("")]
            if not len(chunk):
                continue
            ng = chunk["nearest_gene"]
            chunk = chunk[ng.ne("NA") & ng.ne("") & ng.ne(".")]
            if not len(chunk):
                continue
            for og_id, cnt in chunk.groupby("orthogroup", sort=False).size().items():
                ecc_loci_sp[sp][og_id] += int(cnt)
            chunk = chunk.assign(base_gene=chunk["nearest_gene"].map(base_id))
            ecc_gene_pairs[sp].update(
                zip(chunk["orthogroup"], chunk["base_gene"]))
    ecc_genes_sp = {sp: Counter(og for og, _ in pairs) for sp, pairs in ecc_gene_pairs.items()}

    ecc_loci_mat = pd.DataFrame.from_dict(
        {sp: dict(ecc_loci_sp[sp]) for sp in species}, orient="index").reindex(
        index=species).fillna(0).T.reindex(og_order).fillna(0).astype(int)
    ecc_genes_mat = pd.DataFrame.from_dict(
        {sp: dict(ecc_genes_sp[sp]) for sp in species}, orient="index").reindex(
        index=species).fillna(0).T.reindex(og_order).fillna(0).astype(int)

    # 一致性核对：逐物种汇总后与 recurrence 的总数比较
    for col, mat in (("n_ecc_loci", ecc_loci_mat), ("n_ecc_genes", ecc_genes_mat)):
        s = mat.sum(axis=1).to_numpy()
        mm = int((s != rec[col].to_numpy()).sum())
        if mm:
            print(f"[25][WARN] {col} 逐物种合计与 recurrence 有 {mm} 个 OG 不一致")
    ecc_gene_species = (ecc_genes_mat > 0).sum(axis=1)
    ev = ecc_genes_mat.to_numpy()
    ecc_species_list = [";".join(sp for j, sp in enumerate(species) if ev[i, j] > 0)
                        for i in range(len(og_order))]

    # ---- 4) 全 OG 功能注释（复用 21 的解析逻辑，规则与 enriched 表一致）----
    mod = load_anno21()
    anno_files = {}
    for f in glob.glob(os.path.join(root, "work", "anno", "*")):
        key = os.path.basename(f).rsplit(".", 1)[0]
        anno_files[key] = f
    sym_maps, desc_maps = {}, {}
    for key, f in sorted(anno_files.items()):
        if f.endswith(".gtf"):
            s, d = mod.parse_gtf(f)
        else:
            s, d = mod.parse_gff(f)
        sym_maps[key], desc_maps[key] = s, d
        print(f"[25] 注释解析 {key:<28} sym={len(s):>7} desc={len(d):>7}", flush=True)

    og_tab = pd.read_csv(os.path.join(og_dir, "Orthogroups.tsv"), sep="\t",
                         dtype=str, keep_default_na=False, low_memory=False)
    sp_of_col = {}
    for c in og_tab.columns:
        if c == "Orthogroup":
            continue
        sp_of_col[c[:-4] if c.endswith(".pep") else c] = c

    sym_cache, desc_cache = {}, {}

    def lookup(maps, cache, key, gid):
        ck = (key, gid)
        if ck in cache:
            return cache[ck]
        m = maps.get(key, {})
        out = m.get(gid) or m.get(norm_id(gid)) or m.get(base_id(gid))
        cache[ck] = out
        return out

    anno_cols = ["gene_symbol", "description", "annot_species", "desc_species",
                 "n_annot_members", "example_members"]
    ann_rows = []
    for _, r in og_tab.iterrows():
        ogid = r["Orthogroup"]
        per_sp = {}
        for sp, col in sp_of_col.items():
            cell = r[col]
            if cell and cell.strip():
                genes = [g.strip() for g in cell.split(",") if g.strip()]
                if genes:
                    per_sp[sp] = genes
        order = PRIORITY + [s for s in sorted(per_sp) if s not in PRIORITY]
        rep_sym = rep_sp = ""
        for sp in order:
            if sp not in per_sp:
                continue
            vals = [lookup(sym_maps, sym_cache, sp, g) for g in per_sp[sp]]
            vals = [v for v in vals if v]
            if vals:
                rep_sym = Counter(vals).most_common(1)[0][0]
                rep_sp = sp
                break
        rep_desc = rep_desc_sp = ""
        for sp in order:
            if sp not in per_sp:
                continue
            vals = [lookup(desc_maps, desc_cache, sp, g) for g in per_sp[sp]]
            vals = [v for v in vals if v]
            if vals:
                rep_desc = Counter(vals).most_common(1)[0][0]
                rep_desc_sp = sp
                break
        examples = []
        for sp in list(per_sp)[:]:
            for g in per_sp[sp][:2]:
                s = lookup(sym_maps, sym_cache, sp, g)
                if s:
                    examples.append(f"{sp}:{g}({s})")
                if len(examples) >= 4:
                    break
            if len(examples) >= 4:
                break
        n_members = sum(len(v) for v in per_sp.values())
        n_annot = sum(1 for sp, gs in per_sp.items()
                      for g in gs if lookup(sym_maps, sym_cache, sp, g))
        ann_rows.append((ogid, rep_sym or "", rep_desc or "", rep_sp, rep_desc_sp,
                         int(n_annot), "; ".join(examples[:4])))
    ann = pd.DataFrame(ann_rows, columns=["orthogroup"] + anno_cols).set_index("orthogroup")

    # ---- 5) 组装总表 ----
    out = pd.DataFrame(index=pd.Index(og_order, name="orthogroup"))
    out["orthogroup"] = og_order
    out["n_species_total"] = rec["n_species_total"].to_numpy()
    out["n_species_with_ecc"] = ecc_gene_species.to_numpy()
    out["ecc_species"] = ecc_species_list
    out["n_genes_in_og"] = rec["n_genes_in_og"].to_numpy()
    out["n_duplications_all"] = dup_all.to_numpy()
    out["n_duplications_50pct"] = dup_50.to_numpy()
    out["n_ecc_loci"] = rec["n_ecc_loci"].to_numpy()
    out["n_ecc_genes"] = rec["n_ecc_genes"].to_numpy()
    out["frac_ecc_genes"] = (rec["n_ecc_genes"].to_numpy()
                             / np.maximum(rec["n_genes_in_og"].to_numpy(), 1))
    out["frac_species_with_ecc"] = (out["n_species_with_ecc"].to_numpy()
                                    / np.maximum(out["n_species_total"].to_numpy(), 1))
    out["has_ecc_gene"] = rec["has_ecc_gene"].astype(int).to_numpy()
    out["odds_ratio"] = rec["odds_ratio"].to_numpy()
    out["p_value"] = rec["p_value"].to_numpy()
    out["p_adj"] = rec["p_adj"].to_numpy()
    out["is_enriched_sig"] = ((out["has_ecc_gene"].to_numpy() == 1)
                              & (out["p_adj"].to_numpy() < 0.05)
                              & (out["odds_ratio"].to_numpy() > 1)).astype(int)
    for c in anno_cols:
        out[c] = ann[c].reindex(og_order).fillna("").to_numpy()
    for sp in species:
        out[f"n_genes_{sp}"] = gene_mat[sp].to_numpy()
    for sp in species:
        out[f"n_ecc_genes_{sp}"] = ecc_genes_mat[sp].to_numpy()
    for sp in species:
        out[f"n_ecc_loci_{sp}"] = ecc_loci_mat[sp].to_numpy()

    out_path = os.path.join(fig, "orthogroup_query_table.tsv")
    out.to_csv(out_path, sep="\t", index=False)
    print(f"[25] 输出 {out_path}: {len(out)} 行 × {out.shape[1]} 列")
    print(f"[25] has_ecc_gene={int(out['has_ecc_gene'].sum())}, "
          f"is_enriched_sig={int(out['is_enriched_sig'].sum())}, "
          f"有 symbol={int((out['gene_symbol'] != '').sum())}, "
          f"有描述={int((out['description'] != '').sum())}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
