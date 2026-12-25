#!/usr/bin/env python3
"""00b_join_ecc_annotation.py

以 lab65 的 work/beds/{genome_key}.bed（去重后的唯一区间，BED6）为骨架，
左连 annotated tsv 的注释列，生成 in/ecc_loci/{genome_key}.tsv。

为什么要连：annotated tsv 的 uid 是「分段」粒度（同一区间多个 engine/sample 会有多行），
bed 才是按 (chrom,start,end,strand) 去重后的唯一位点集，其行数严格等于
summary_species.tsv 的 n_unique。所以坐标以 bed 为准，注释按 uid 回连。

输出列（制表符分隔，带表头）：
  genome_key uid chrom start end strand n_segments source_type
  Annotation Distance_to_TSS Nearest_PromoterID Gene_Name repeat_hit anno_status

注释缺失（该物种 tsv 被 lab65 后台批次重写、尚未同步）时，注释列统一填 NA。
"""
from __future__ import annotations

import argparse
import gzip
import os
import sys

BED_COLS = ["chrom", "start", "end", "uid", "score", "strand"]

TSV_MAP = {
    "n_segments": "n_segments",
    "source_type": "source_type",
    "Annotation": "Annotation",
    "Distance to TSS": "Distance_to_TSS",
    "Nearest PromoterID": "Nearest_PromoterID",
    "Gene Name": "Gene_Name",
    "repeat_hit": "repeat_hit",
    "anno_status": "anno_status",
}
OUT_COLS = ["genome_key", "uid", "chrom", "start", "end", "strand"] + list(TSV_MAP.values())


def open_maybe_gz(path: str):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt")


def load_annotation(path: str, wanted: set[str]) -> dict[str, dict[str, str]]:
    """返回 uid -> 注释列；同一 uid 只保留首次出现（分段信息对区间级无意义）。"""
    ann: dict[str, dict[str, str]] = {}
    with open_maybe_gz(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(header)}
        if "uid" not in idx:
            raise SystemExit(f"[ERROR] no uid column in {path}")
        src = [(TSV_MAP[c], idx[c]) for c in TSV_MAP if c in idx]
        for line in fh:
            f = line.rstrip("\n").split("\t")
            uid = f[idx["uid"]]
            if uid not in wanted or uid in ann:
                continue
            ann[uid] = {dst: (f[i] if i < len(f) else "NA") for dst, i in src}
    return ann


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default="/home/siyangming/PlanteccDNADB/eccEvolution")
    ap.add_argument("--map", required=True)
    args = ap.parse_args()
    root = args.root

    with open(args.map) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        rows = [dict(zip(header, line.rstrip("\n").split("\t"))) for line in fh if line.strip()]

    summary: list[tuple[str, int, int, int]] = []
    for row in rows:
        gkey = row["genome_key"]
        tsv_name = row.get("ecc_tsv", "NA")
        bed = os.path.join(root, "in", "ecc_loci", f"{gkey}.bed")
        if not os.path.exists(bed):
            print(f"  [WARN] no bed for {gkey}, skip", file=sys.stderr)
            continue

        recs: list[tuple[str, list[str]]] = []
        with open(bed) as fh:
            for line in fh:
                f = line.rstrip("\n").split("\t")
                if len(f) < 6:
                    continue
                recs.append((f[3], f))

        ann: dict[str, dict[str, str]] = {}
        if tsv_name != "NA":
            tsv = os.path.join(root, "in", "ecc_anno", tsv_name)
            if os.path.exists(tsv):
                ann = load_annotation(tsv, {r[0] for r in recs})

        out = os.path.join(root, "in", "ecc_loci", f"{gkey}.tsv")
        with open(out + ".tmp", "w") as fh:
            fh.write("\t".join(OUT_COLS) + "\n")
            for _uid, f in recs:
                a = ann.get(_uid, {})
                line = [gkey, f[3], f[0], f[1], f[2], f[5] if len(f) > 5 else "."]
                line += [a.get(c, "NA") for c in TSV_MAP.values()]
                fh.write("\t".join(line) + "\n")
        os.replace(out + ".tmp", out)
        n_ann = sum(1 for _u, _f in recs if _u in ann)
        summary.append((gkey, len(recs), n_ann, 1 if ann else 0))
        print(f"  {gkey:<32} loci={len(recs):>9}  annotated={n_ann:>9}  source={'tsv' if ann else 'NA'}")

    print("\n[00b] genome_key\tloci\tannotated\thas_tsv")
    for r in summary:
        print("[00b]\t" + "\t".join(map(str, r)))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
