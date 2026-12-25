#!/usr/bin/env python3
"""05a_rename_rm_bed.py -- 把 RepeatMasker BED 的染色体名统一到 ecc 位点命名。

背景：Amaranthus 的 RM gff3 用 NCBI 的 CM* 名，而 ecc 位点与注释用 1A..17A；
两者只能靠序列长度配对（长度唯一）。其余物种名字本就一致，脚本会直接跳过。

用法：
  python3 05a_rename_rm_bed.py --bed rm.bed --sizes work/chrom_sizes/{gkey}.sizes \
      --fai /path/to/{genome}.fa.gz.fai --out rm.renamed.bed
"""
from __future__ import annotations

import argparse
import os
from collections import defaultdict


def read_sizes(path: str) -> dict[str, int]:
    d = {}
    with open(path) as fh:
        for line in fh:
            c, n = line.rstrip("\n").split("\t")[:2]
            d[c] = int(n)
    return d


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bed", required=True)
    ap.add_argument("--sizes", required=True)
    ap.add_argument("--fai", required=True)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    target = read_sizes(args.sizes)          # ecc/注释命名 -> 长度
    if not os.path.exists(args.fai):
        __import__("shutil").copyfile(args.bed, args.out)
        return 0
    rm_len = read_sizes(args.fai)            # RM/fasta 命名 -> 长度

    with open(args.bed) as fh:
        chroms = {l.split("\t", 1)[0] for l in fh if l.strip()}
    if chroms & set(target):
        __import__("shutil").copyfile(args.bed, args.out)
        print(f"[05a] 命名已一致（{len(chroms)} 条），跳过")
        return 0

    by_len = defaultdict(list)
    for name, n in target.items():
        by_len[n].append(name)
    mapping = {}
    for name, n in rm_len.items():
        cand = by_len.get(n, [])
        if len(cand) == 1:
            mapping[name] = cand[0]
    if not mapping:
        print("[05a][WARN] 无法按长度建立映射")
        __import__("shutil").copyfile(args.bed, args.out)
        return 0

    with open(args.bed) as fi, open(args.out, "w") as fo:
        for line in fi:
            f = line.rstrip("\n").split("\t")
            f[0] = mapping.get(f[0], f[0])
            fo.write("\t".join(f) + "\n")
    print(f"[05a] 重命名 {len(mapping)} 条染色体（按长度配对）")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
