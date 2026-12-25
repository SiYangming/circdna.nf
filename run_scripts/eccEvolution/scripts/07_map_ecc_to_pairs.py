#!/usr/bin/env python3
"""07_map_ecc_to_pairs.py -- 用 MCScanX 共线性块把 ecc 区间跨物种映射，并判定保守性。

两个必须注意的方法问题（实测数据给出的）：
  1. 方向：collinearity 文件里第一个物种是 A、第二个是 B；反向（B→A）必须把锚点对
     和染色体名一起交换，不能直接把 B 当作 A 用（否则块内取点会全空）。
  2. 巨型区间：ecc 区间跨度差异极大（Arabidopsis 均值 54 kb，另有 1.1 万个 >1 Mb），
     若目标物种用「任意重叠」判定，几乎所有映射位置都会落进某个大区间里，支持率虚高。
     因此支持判定只接受跨度 <= MAX_SUPPORT_SPAN（默认 10 kb）的目标位点，
     大区间仍写入映射表但标 support=0，便于复核。

输出：
  out/synteny/{src}_to_{dst}.tsv.gz   src_uid dst_chrom dst_start dst_end dst_uid support
  out/{genome_key}_conservation.tsv   uid n_species_support n_species_total supporting_species
                                      conservation_class mapped_in_synteny source
  分类（2026-12-17 修复）：n_species_support>=1（至少 1 个其他物种的双向互惠支持）→ conserved；
  n==0 且 mapped_in_synteny（落入共线性块）→ species_specific；否则 NA。
  支持边口径与 20_conservation_upset.py 一致：仅 A→B 与 B→A 均 support==1 且 dst_uid 非空
  的双向互惠边（等价于两端区间均 <=10 kb 且互为共线性对应）；单倍型 hap1/hap2 归并到
  同一 species_dir，hap 间互惠边不计入跨物种 conserved，只记 mapped_in_synteny。
"""
from __future__ import annotations

import argparse
import gzip
import os
import re
from collections import defaultdict

import numpy as np
import pandas as pd

TOKEN = re.compile(r"\s+")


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

def read_gff_coords(path: str) -> dict[str, tuple[str, int, int]]:
    d: dict[str, tuple[str, int, int]] = {}
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                continue
            d[f[1]] = (f[0], int(f[2]), int(f[3]))
    return d


def parse_collinearity(path: str):
    """yield (chrom_a, chrom_b, orientation, [(gene_a, gene_b), ...])"""
    chrom_a = chrom_b = None
    orientation = "plus"
    anchors: list[tuple[str, str]] = []
    with open(path) as fh:
        for line in fh:
            if line.startswith("## Alignment"):
                if anchors and chrom_a is not None:
                    yield chrom_a, chrom_b, orientation, anchors
                m = re.search(r"(\S+)&(\S+)\s+(plus|minus)\s*$", line.strip())
                if m is None:
                    chrom_a, chrom_b, orientation, anchors = None, None, "plus", []
                    continue
                chrom_a, chrom_b, orientation = m.group(1), m.group(2), m.group(3)
                anchors = []
            elif ":" in line and chrom_a is not None:
                toks = TOKEN.split(line.strip())
                rest = toks[2:]  # 跳过 "0-" "0:"
                anchors.extend((rest[i], rest[i + 1]) for i in range(0, len(rest) - 1, 3))
    if anchors and chrom_a is not None:
        yield chrom_a, chrom_b, orientation, anchors


def load_ecc_full(path: str) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", header=0, dtype={"chrom": str, "uid": str},
                       usecols=["uid", "chrom", "start", "end"])


def load_ecc_bed(path: str) -> pd.DataFrame:
    return pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2, 3],
                       names=["chrom", "start", "end", "uid"], dtype={"chrom": str})


def map_direction(a: str, b: str, src: str, root: str, outdir: str,
                  max_support_span: int, max_src: int, reuse: bool = False):
    """返回 (hits_df, mapped_uids_set)；mapped_uids = 出现在映射文件中的 src_uid。"""
    dst = b if src == a else a
    key = f"{a}__{b}"
    coll = os.path.join(root, "work", "mcscanx", key, f"{key}.collinearity")
    if not os.path.exists(coll):
        return pd.DataFrame(columns=["a_uid", "b_uid"]), set()

    out = os.path.join(outdir, f"{src}_to_{dst}.tsv.gz")
    if reuse and os.path.exists(out):
        df = pd.read_csv(out, sep="\t", dtype={"src_uid": str, "dst_uid": str},
                         keep_default_na=False)
        hit_mask = ((df["support"].astype(str).to_numpy() == "1") &
                    (df["dst_uid"].astype(str).to_numpy() != ""))
        mapped = set(df["src_uid"].astype(str)) - {""}
        print(f"  [04] {src} -> {dst}: 复用已有映射 mapped={len(mapped)} "
              f"supported={int(hit_mask.sum())}")
        return pd.DataFrame({"a_uid": df["src_uid"].to_numpy()[hit_mask],
                             "b_uid": df["dst_uid"].to_numpy()[hit_mask]}), mapped

    gc = {a: read_gff_coords(os.path.join(root, "work", "gff", f"{a}.gff")),
          b: read_gff_coords(os.path.join(root, "work", "gff", f"{b}.gff"))}
    src_tsv = os.path.join(root, "in", "ecc_loci", f"{src}.tsv")
    dst_bed = os.path.join(root, "in", "ecc_loci", f"{dst}.bed")
    # 无 ecc 位点的物种（如 Amaranthus hap2）不参与映射，直接跳过
    if not os.path.exists(src_tsv) or not os.path.exists(dst_bed):
        print(f"  [04] {src} -> {dst}: 跳过（缺位点表）")
        return pd.DataFrame(columns=["a_uid", "b_uid"]), set()
    ecc_src = load_ecc_full(src_tsv)
    # 体量控制：Oryza 1780 万位点逐点映射不现实，按等步长确定性抽样（可复现），
    # 抽样步长会打印出来，报告里须标注。
    if max_src and len(ecc_src) > max_src:
        step = int(np.ceil(len(ecc_src) / max_src))
        ecc_src = ecc_src.iloc[::step].copy()
        print(f"  [04] {src} 位点 {len(ecc_src) * step} 抽样 1/{step} -> {len(ecc_src)}")
    bed_dst = load_ecc_bed(dst_bed)

    src_by_chrom = {c: g.sort_values("start") for c, g in ecc_src.groupby("chrom")}
    dst_by_chrom = {}
    for c, g in bed_dst.groupby("chrom"):
        g = g.sort_values("start")
        dst_by_chrom[c] = (g["start"].to_numpy(), g["end"].to_numpy(),
                           (g["end"] - g["start"]).to_numpy(), g["uid"].to_numpy())

    hits: list[tuple[str, str]] = []
    mapped_rows: list[tuple] = []

    for chrom_a, chrom_b, orientation, anchors in parse_collinearity(coll):
        if not anchors:
            continue

        # 两个坑必须同时处理（2026-12-14 修复）：
        # (1) 列顺序：MCScanX 的 alignment 里两条染色体谁在前由染色体名排序决定，
        #     不等于 sp_a/sp_b（实测 Tragopogon hap1__hap2 里 CDXADE/hap2 在前），
        #     所以按基因属于哪套 gff 判定物种，chrom 也从基因的 gff 取；
        # (2) minus 块：源坐标升序时目标坐标是降序，np.interp 要求 xp 递增，
        #     原来的 bx[::-1] 只反转了 b、a 没动，等于把锚点配对打乱（映射全空）。
        #     这里用 q=-a 把轴翻正，再对区间两端分别插值。
        pairs = []
        for g1, g2 in anchors:
            if g1 in gc[a] and g2 in gc[b]:
                ga, gb = g1, g2
            elif g2 in gc[a] and g1 in gc[b]:
                ga, gb = g2, g1
            else:
                continue
            ca, sa, _ea = gc[a][ga]
            cb, sb, _eb = gc[b][gb]
            if src == a:
                pairs.append(((ca, sa), (cb, sb)))
            else:
                pairs.append(((cb, sb), (ca, sa)))
        if len(pairs) < 2:
            continue

        by_pair: dict[tuple[str, str], list[tuple[int, int]]] = defaultdict(list)
        for (c_src, s_src), (c_dst, s_dst) in pairs:
            by_pair[(c_src, c_dst)].append((s_src, s_dst))

        for (chrom_src, chrom_dst), anchored in by_pair.items():
            sub = src_by_chrom.get(chrom_src)
            if sub is None or len(anchored) < 2:
                continue
            ax = np.array([x for x, _ in anchored], dtype=np.int64)
            bx = np.array([y for _, y in anchored], dtype=np.int64)
            order = np.argsort(ax)
            ax, bx = ax[order], bx[order]

            lo, hi = int(ax.min()), int(ax.max())
            sel = sub[(sub["start"] >= lo) & (sub["start"] <= hi)]
            if sel.empty:
                continue
            a_start = sel["start"].to_numpy()
            a_end = sel["end"].to_numpy()
            if orientation == "minus":
                q = (-ax.astype(np.float64))[::-1]
                bq = bx[::-1].astype(np.float64)
                bs = np.interp(-a_start.astype(np.float64), q, bq)
                be = np.interp(-a_end.astype(np.float64), q, bq)
                b_start = np.minimum(bs, be).astype(np.int64)
                b_end = np.maximum(bs, be).astype(np.int64)
            else:
                b_start = np.interp(a_start.astype(np.float64),
                                    ax.astype(np.float64), bx.astype(np.float64)).astype(np.int64)
                b_end = b_start + (a_end - a_start)

            arr = dst_by_chrom.get(chrom_dst)
            if arr is None:
                for uid, s, e in zip(sel["uid"], b_start, b_end):
                    mapped_rows.append((uid, chrom_dst, int(s), int(e), "", 0))
                continue

            ts, te, tlen, tuid = arr
            idx = np.searchsorted(ts, b_end, side="right") - 1
            for k in range(len(a_start)):
                uid, s, e = sel["uid"].iat[k], int(b_start[k]), int(b_end[k])
                j = idx[k]
                hit_uid, support = "", 0
                while j >= 0 and te[j] > s:
                    if ts[j] < e and tlen[j] <= max_support_span:
                        hit_uid, support = tuid[j], 1
                        break
                    j -= 1
                mapped_rows.append((uid, chrom_dst, s, e, hit_uid, support))
                if support:
                    hits.append((uid, hit_uid))

    out = os.path.join(outdir, f"{src}_to_{dst}.tsv.gz")
    with gzip.open(out, "wt") as fh:
        fh.write("src_uid\tdst_chrom\tdst_start\tdst_end\tdst_uid\tsupport\n")
        for r in mapped_rows:
            fh.write("\t".join(map(str, r)) + "\n")
    print(f"  [04] {src} -> {dst}: mapped={len(mapped_rows):>10}  supported={len(hits):>9}")
    mapped = {str(r[0]) for r in mapped_rows if str(r[0])}
    return pd.DataFrame(hits, columns=["a_uid", "b_uid"]), mapped


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(_ROOT))
    ap.add_argument("--pairs-only", default="", help="a__b,b__c 限定配对")
    ap.add_argument("--max-support-span", type=int, default=10000,
                    help="判定支持时允许的目标区间最大跨度（bp）")
    ap.add_argument("--max-src", type=int, default=1000000,
                    help="每个源物种最多参与映射的位点数（超出则等步长抽样）")
    ap.add_argument("--reuse", action="store_true",
                    help="复用 out/synteny 已有映射文件，只重算保守性汇总")
    args = ap.parse_args()
    root = args.root
    outdir = os.path.join(root, "out", "synteny")
    os.makedirs(outdir, exist_ok=True)

    pairs = pd.read_csv(os.path.join(root, "config", "synteny_pairs.tsv"), sep="\t")
    if args.pairs_only:
        keep = set(args.pairs_only.split(","))
        pairs = pairs[pairs.apply(lambda r: f"{r.sp_a}__{r.sp_b}" in keep, axis=1)]

    smap = pd.read_csv(os.path.join(root, "config", "species_map.tsv"), sep="\t")
    gkey_to_sp = dict(zip(smap["genome_key"], smap["species_dir"]))
    support: dict[tuple[str, str], set[str]] = defaultdict(set)
    mapped_uids: dict[str, set[str]] = defaultdict(set)
    for r in pairs.itertuples():
        # 与 20_conservation_upset.py 一致：只用双向互惠支持边
        # （A→B 与 B→A 均 support==1 且 dst_uid 非空；等价于两端区间均 <=10 kb 且互为共线性对应）。
        hits_by_src = {}
        for src, dst in ((r.sp_a, r.sp_b), (r.sp_b, r.sp_a)):
            hits, mapped = map_direction(r.sp_a, r.sp_b, src, root, outdir,
                                         args.max_support_span, args.max_src, args.reuse)
            mapped_uids[src].update(mapped)
            hits_by_src[src] = hits
        hits_ab = hits_by_src[r.sp_a]
        hits_ba = hits_by_src[r.sp_b]
        if hits_ab.empty or hits_ba.empty:
            continue
        # hits_ab: (a_uid in sp_a, b_uid in sp_b)；hits_ba: (a_uid in sp_b, b_uid in sp_a)
        ab = pd.DataFrame({"a_uid": hits_ab["a_uid"].astype(str),
                           "b_uid": hits_ab["b_uid"].astype(str)})
        ba = pd.DataFrame({"b_uid": hits_ba["a_uid"].astype(str),
                           "a_uid": hits_ba["b_uid"].astype(str)})
        mutual = ab.merge(ba, on=["a_uid", "b_uid"], how="inner").drop_duplicates()
        if mutual.empty:
            continue
        la = gkey_to_sp.get(r.sp_a, r.sp_a)
        lb = gkey_to_sp.get(r.sp_b, r.sp_b)
        # 双单倍型（hap1/hap2）同属 species_dir：hap 间的共线性不算跨物种保守，
        # 只记入 mapped_in_synteny（判 species_specific）
        if la == lb:
            continue
        for uid in mutual["a_uid"].unique():
            support[(r.sp_a, uid)].add(lb)
        for uid in mutual["b_uid"].unique():
            support[(r.sp_b, uid)].add(la)

    keys = sorted({r.sp_a for r in pairs.itertuples()} | {r.sp_b for r in pairs.itertuples()})
    for k in keys:
        tsv = os.path.join(root, "in", "ecc_loci", f"{k}.tsv")
        if not os.path.exists(tsv):
            print(f"[04] {k} 无位点表，跳过保守性汇总")
            continue
        ecc = load_ecc_full(tsv)
        recs = []
        for uid in ecc["uid"]:
            uid_s = str(uid)
            sp = sorted(support.get((k, uid_s), ()))
            n = len(sp)
            mapped = uid_s in mapped_uids.get(k, set())
            # 修复（2026-12-17）：n>=1 即至少 1 个其他物种共线性支持（共 >=2 物种） = conserved；
            # n==0 但落入共线性块（mapped）= species_specific；否则 NA。
            if n >= 1:
                cls = "conserved"
            elif mapped:
                cls = "species_specific"
            else:
                cls = "NA"
            n_total = n + 1 if cls == "conserved" else (1 if cls == "species_specific" else 0)
            recs.append((uid, n, n_total, ",".join(sp), cls, mapped, gkey_to_sp.get(k, k)))
        df = pd.DataFrame(recs, columns=["uid", "n_species_support", "n_species_total",
                                         "supporting_species", "conservation_class",
                                         "mapped_in_synteny", "source"])
        df.to_csv(os.path.join(root, "out", f"{k}_conservation.tsv"), sep="\t", index=False)
        print(f"[04] {k:<32} {df['conservation_class'].value_counts().to_dict()}")

    print("[04] 完成")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
