#!/usr/bin/env python3
"""07_haplotype_subgenome.py -- 单倍型对比与小面亚基因组比较（文档 4.3）

输入：
  out/synteny/{a}_to_{b}.tsv.gz   04 产出的跨（单倍型）映射
  in/ecc_loci/{k}.bed         位点
  work/chrom_sizes/{sp}.sizes     染色体长度（算密度）
输出：
  out/haplotype_compare.tsv       hap 对：总数 / 共享 / 特有 / 未映射
  out/subgenome_wheat.tsv         小麦 A/B/D：位点数、亚基因组长度、密度
  out/{genome_key}_length_dist.tsv 长度分布（log10 分箱计数，供 R 画图）
"""
from __future__ import annotations

import argparse
import gzip
import os
import re
from collections import Counter, defaultdict

import numpy as np
import pandas as pd

BINS = np.array([0, 50, 100, 200, 300, 500, 750, 1000, 1500, 2000, 3000, 5000,
                 7500, 10000, 20000, 50000, 100000, 10**9], dtype=np.int64)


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

def read_bed(path: str) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2, 3],
                       names=["chrom", "start", "end", "uid"], dtype={"chrom": str})


def read_map(path: str) -> pd.DataFrame:
    if not os.path.exists(path):
        return pd.DataFrame(columns=["src_uid", "dst_chrom", "dst_start", "dst_end", "dst_uid", "support"])
    return pd.read_csv(path, sep="\t", dtype={"src_uid": str, "dst_chrom": str, "dst_uid": str},
                       keep_default_na=False)


def read_sizes(path: str) -> dict[str, int]:
    d = {}
    if os.path.exists(path):
        with open(path) as fh:
            for line in fh:
                c, n = line.rstrip("\n").split("\t")[:2]
                d[c] = int(n)
    return d


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(_ROOT))
    args = ap.parse_args()
    root = args.root
    smap = pd.read_csv(os.path.join(root, "config", "species_map.tsv"), sep="\t")

    # ---- 1) 单倍型 ----
    hap_rows = []
    for grp, g in smap.dropna(subset=["haplotype_group"]).groupby("haplotype_group"):
        keys = list(g["genome_key"])
        if len(keys) < 2:
            continue
        a, b = keys[0], keys[1]
        bed_a = os.path.join(root, "in", "ecc_loci", f"{a}.bed")
        bed_b = os.path.join(root, "in", "ecc_loci", f"{b}.bed")
        n_a = sum(1 for _ in open(bed_a)) if os.path.exists(bed_a) else 0
        n_b = sum(1 for _ in open(bed_b)) if os.path.exists(bed_b) else 0
        m = read_map(os.path.join(root, "out", "synteny", f"{a}_to_{b}.tsv.gz"))
        if len(m):
            uid_col = "src_uid" if "src_uid" in m.columns else "a_uid"
            if "support" in m.columns:
                n_shared = int(m.loc[m["support"].astype(str) == "1", uid_col].nunique())
            else:
                n_shared = int(m.loc[m["dst_uid"].ne(""), uid_col].nunique())
            n_mapped = int(m[uid_col].nunique())
        else:
            n_shared = n_mapped = 0
        hap_rows.append((grp, a, b, n_a, n_b, n_shared,
                         n_mapped - n_shared, n_a - n_mapped))
    pd.DataFrame(hap_rows, columns=["group", "hap_a", "hap_b", "n_loci_a", "n_loci_b",
                                    "n_shared", "n_a_mapped_not_ecc_in_b",
                                    "n_a_unmapped"]).to_csv(
        os.path.join(_FIG, "haplotype_compare.tsv"), sep="\t", index=False)

    # ---- 2) 小麦亚基因组 ----
    wheat_bed = os.path.join(root, "in", "ecc_loci", "Triticum_aestivum.bed")
    if os.path.exists(wheat_bed):
        bed = read_bed(wheat_bed)
        sub = bed["chrom"].str.extract(r"(\d?)([ABD])$", expand=True)[1]
        bed = bed.assign(subgenome=sub.fillna("unassigned"))
        sizes = read_sizes(os.path.join(root, "work", "chrom_sizes", "Triticum_aestivum.sizes"))
        chrom_sub = {c: (re.search(r"([ABD])$", c).group(1) if re.search(r"([ABD])$", c) else "unassigned")
                     for c in sizes}
        sub_len = Counter()
        for c, n in sizes.items():
            sub_len[chrom_sub[c]] += n
        cnt = bed.groupby("subgenome").size().rename("n_loci").reset_index()
        cnt["subgenome_bp"] = cnt["subgenome"].map(sub_len).fillna(0).astype("int64")
        cnt["loci_per_Mb"] = cnt["n_loci"] / (cnt["subgenome_bp"] / 1e6)
        cnt.to_csv(os.path.join(_FIG, "subgenome_wheat.tsv"), sep="\t", index=False)
        print(cnt)
        # 逐染色体表（箱线图与统计检验用）
        cc = bed.groupby(["chrom", "subgenome"]).size().rename("n_loci").reset_index()
        cc["chrom_bp"] = cc["chrom"].map(sizes)
        cc = cc[cc["subgenome"].isin(["A", "B", "D"]) & cc["chrom_bp"].notna()].copy()
        cc["loci_per_Mb"] = cc["n_loci"] / (cc["chrom_bp"] / 1e6)
        cc.to_csv(os.path.join(_FIG, "subgenome_wheat_chrom.tsv"), sep="\t", index=False)
        print(f"[07] subgenome_wheat_chrom.tsv: {len(cc)} 条染色体")

    # ---- 3) 长度分布 ----
    for bed_path in sorted(__import__("glob").glob(os.path.join(root, "in", "ecc_loci", "*.bed"))):
        gk = os.path.basename(bed_path)[:-4]
        lens = pd.read_csv(bed_path, sep="\t", header=None, usecols=[1, 2],
                           names=["start", "end"]).eval("end - start").to_numpy()
        if lens.size == 0:
            continue
        idx = np.digitize(lens, BINS) - 1
        counts = np.bincount(idx, minlength=len(BINS) - 1)
        pd.DataFrame({"bin_lower": BINS[:-1], "bin_upper": BINS[1:], "n": counts}).to_csv(
            os.path.join(_FIG, f"{gk}_length_dist.tsv"), sep="\t", index=False)

    print("[07] out/haplotype_compare.tsv / out/subgenome_wheat.tsv / out/*_length_dist.tsv 已生成")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
