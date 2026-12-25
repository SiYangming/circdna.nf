#!/usr/bin/env python3
"""20_conservation_upset.py -- 基于跨物种共线性支持边做 Union-Find 聚类，生成保守位点簇 UpSet 输入。

修复（2026-12-17）：
  - 旧的按 (source, supporting_species) 计数会漏掉 source、且同一组真实物种集合会因不同参考视角被重复计数。
  - 新方法：对 out/synteny/{src}_to_{dst}.tsv.gz 中 support==1 且 dst_uid 非空的**双向互惠**
    边（A→B 与 B→A 都 support==1，等价于两端区间均 <=10 kb 且互为共线性对应；避免单向多对多/
    超长源区间造成巨型连通分量）做 Union-Find，合并互为共线性对应的 eccDNA 位点为唯一
    conserved locus cluster；每个簇的物种集合 full_species 包含簇内全部成员物种（含原 source），
    只在 UpSet 计一次。
  - 双单倍型按 config/species_map.tsv 的 species_dir 归并为同一物种名（hap1/hap2 不互相算两个物种）。
输出：
  out/conservation_upset.tsv             full_species, n_species, n_loci（n_loci=唯一簇数，降序）
  out/conservation_clusters.tsv.gz       簇审计表（cluster_id, full_species, n_species, n_member_nodes, member_genome_keys）
  out/conservation_upset_by_source.tsv   旧视角计数（仅供审计，不可直接相加作全物种交集）
"""
from __future__ import annotations

import argparse
import os
from collections import defaultdict
from pathlib import Path

import numpy as np
import pandas as pd


def _evo_paths():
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
    return root, root / "out"


_ROOT, _FIG = _evo_paths()


class DSU:
    __slots__ = ("parent", "rank")

    def __init__(self):
        self.parent = {}
        self.rank = {}

    def find(self, x):
        p = self.parent
        if x not in p:
            p[x] = x
            self.rank[x] = 0
            return x
        while p[x] != x:
            p[x] = p[p[x]]
            x = p[x]
        return x

    def union(self, a, b):
        ra, rb = self.find(a), self.find(b)
        if ra == rb:
            return
        if self.rank[ra] < self.rank[rb]:
            ra, rb = rb, ra
        self.parent[rb] = ra
        if self.rank[ra] == self.rank[rb]:
            self.rank[ra] += 1


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(_ROOT))
    args = ap.parse_args()
    root = Path(args.root)
    outdir = root / "out"
    syn_dir = outdir / "synteny"
    outdir.mkdir(parents=True, exist_ok=True)
    if not syn_dir.is_dir():
        raise SystemExit(f"[20] missing {syn_dir}")

    smap_p = root / "config" / "species_map.tsv"
    smap = pd.read_csv(smap_p, sep="\t")
    gkey_to_sp = dict(zip(smap["genome_key"], smap["species_dir"]))

    pairs_p = root / "config" / "synteny_pairs.tsv"
    pairs = pd.read_csv(pairs_p, sep="\t")
    dsu = DSU()
    n_edges = 0
    n_files = 0

    def read_support_edges(fp):
        """读取一个方向文件里 support==1 且 dst_uid 非空的 (src_uid, dst_uid) 集合。"""
        es = set()
        for chunk in pd.read_csv(fp, sep="\t",
                                 usecols=lambda c: c in ("src_uid", "dst_uid", "support"),
                                 dtype={"src_uid": str, "dst_uid": str},
                                 keep_default_na=False, chunksize=2_000_000):
            if "support" not in chunk.columns or "dst_uid" not in chunk.columns:
                continue
            sup = chunk["support"].astype(str).to_numpy()
            mask = (sup == "1") & (chunk["dst_uid"].astype(str).to_numpy() != "")
            if not mask.any():
                continue
            su = chunk["src_uid"].astype(str).to_numpy()[mask]
            du = chunk["dst_uid"].astype(str).to_numpy()[mask]
            for u, v in zip(su, du):
                if u and v:
                    es.add((u, v))
        return es

    for r in pairs.itertuples():
        f_ab = syn_dir / f"{r.sp_a}_to_{r.sp_b}.tsv.gz"
        f_ba = syn_dir / f"{r.sp_b}_to_{r.sp_a}.tsv.gz"
        e_ab = set()
        e_ba = set()
        if f_ab.exists():
            n_files += 1
            print(f"[20] reading {f_ab.name}", flush=True)
            e_ab = read_support_edges(f_ab)
        if f_ba.exists():
            n_files += 1
            print(f"[20] reading {f_ba.name}", flush=True)
            e_ba = read_support_edges(f_ba)
        # 只保留双向互惠边（A→B 且 B→A 都 support==1）：等价于两端区间都 <=10 kb 且互为共线性对应，
        # 避免单向多对多/超长源区间把 Union-Find 串成巨型连通分量。
        n_mut = 0
        for u, v in e_ab:
            if (v, u) in e_ba:
                dsu.union((r.sp_a, u), (r.sp_b, v))
                n_mut += 1
        n_edges += n_mut
        print(f"[20]   {r.sp_a} <-> {r.sp_b}: directed={len(e_ab)}/{len(e_ba)} mutual={n_mut}",
              flush=True)
    print(f"[20] files={n_files} mutual_edges={n_edges:,} nodes={len(dsu.parent):,}", flush=True)

    # 聚合连通分量：簇内物种集合（按 species_dir 归并 haplotype）、成员节点数、genome_keys
    cluster_species = defaultdict(set)
    cluster_gkeys = defaultdict(set)
    cluster_n = defaultdict(int)
    for node in list(dsu.parent.keys()):
        root_node = dsu.find(node)
        gk, uid = node
        cluster_species[root_node].add(gkey_to_sp.get(gk, gk))
        cluster_gkeys[root_node].add(gk)
        cluster_n[root_node] += 1

    rows = []
    cluster_rows = []
    cid = 0
    for root_node, sps in cluster_species.items():
        if len(sps) < 2:
            continue
        full = ",".join(sorted(sps))
        cid += 1
        rows.append((full, len(sps)))
        cluster_rows.append((cid, full, len(sps), cluster_n[root_node],
                             ",".join(sorted(cluster_gkeys[root_node]))))

    if rows:
        df = pd.DataFrame(rows, columns=["full_species", "n_species"])
        df = df.groupby(["full_species", "n_species"], as_index=False).size()
        df = df.rename(columns={"size": "n_loci"}).sort_values("n_loci", ascending=False)
    else:
        df = pd.DataFrame(columns=["full_species", "n_species", "n_loci"])
    df.to_csv(outdir / "conservation_upset.tsv", sep="\t", index=False)
    pd.DataFrame(cluster_rows, columns=["cluster_id", "full_species", "n_species",
                                        "n_member_nodes", "member_genome_keys"]).to_csv(
        outdir / "conservation_clusters.tsv.gz", sep="\t", index=False, compression="gzip")

    # 旧视角表（仅审计，不可相加）；读取各 genome 的 conservation 文件
    src_rows = []
    for f in sorted(outdir.glob("*_conservation.tsv")):
        gk = f.name.replace("_conservation.tsv", "")
        if gk == "summary":
            continue
        for chunk in pd.read_csv(f, sep="\t",
                                 usecols=lambda c: c in ("supporting_species", "conservation_class"),
                                 dtype=str, keep_default_na=False, chunksize=2_000_000):
            c = chunk[chunk["conservation_class"] == "conserved"]
            if c.empty:
                continue
            for combo, n in c["supporting_species"].value_counts().items():
                src_rows.append((gk, combo, int(n)))
    if src_rows:
        pd.DataFrame(src_rows, columns=["source", "supporting_species", "n_loci_by_source"]) \
            .groupby(["source", "supporting_species"], as_index=False)["n_loci_by_source"].sum() \
            .sort_values("n_loci_by_source", ascending=False) \
            .to_csv(outdir / "conservation_upset_by_source.tsv", sep="\t", index=False)

    print(f"[20] clusters with >=2 species={cid:,}; species sets={len(df)}; "
          f"total conserved clusters={int(df['n_loci'].sum()) if len(df) else 0:,}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
