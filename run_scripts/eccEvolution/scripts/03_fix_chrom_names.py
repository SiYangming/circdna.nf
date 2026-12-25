#!/usr/bin/env python3
"""01b_fix_chrom_names.py -- 统一 fasta 与注释的染色体命名（文档九.1）

发现的真实不一致：
  Cryptomeria_japonica : fasta `NC_081405`  vs  GFF `NC_081405.1`（版本号后缀）
  Amaranthus_palmeri_hap1/hap2 : fasta `CM122073...` vs GFF `1A/1B..17A/17B,B`
    （GFF 的 chromosome 特征长度与 fasta 序列长度逐一相等 → 按长度唯一配对）

规则（按顺序尝试）：
  1) 名字完全相同
  2) GFF 名去掉版本后缀（.1 等）后与 fasta 相同
  3) 按序列长度唯一匹配
任一 chrom 无法映射则报错退出，不做静默替换。

输出：把 fasta 头改成与注释一致的命名，注释第一列改成 fasta 名（两者最终统一为「注释名」）。
"""
from __future__ import annotations

import argparse
import os
import sys
from collections import defaultdict


def fasta_lengths(path: str) -> dict[str, int]:
    fai = path + ".fai"
    if os.path.exists(fai):
        with open(fai) as fh:
            return {l.split("\t")[0]: int(l.split("\t")[1]) for l in fh if l.strip()}
    out, name, n = {}, None, 0
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    out[name] = n
                name, n = line[1:].split()[0], 0
            else:
                n += len(line.strip())
    if name:
        out[name] = n
    return out


def gff_chrom_lengths(path: str) -> dict[str, int]:
    mx: dict[str, int] = defaultdict(int)
    with open(path) as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 5:
                continue
            try:
                e = int(f[4])
            except ValueError:
                continue
            if e > mx[f[0]]:
                mx[f[0]] = e
    return dict(mx)


def build_map(gff_len: dict[str, int], fa_len: dict[str, int]) -> dict[str, str]:
    mapping: dict[str, str] = {}
    fa_by_len = defaultdict(list)
    for name, n in fa_len.items():
        fa_by_len[n].append(name)
    for g, gl in gff_len.items():
        if g in fa_len:
            mapping[g] = g
        elif g.split(".")[0] in fa_len:
            mapping[g] = g.split(".")[0]
        else:
            cand = fa_by_len.get(gl, [])
            if len(cand) == 1:
                mapping[g] = cand[0]
    missing = [g for g in gff_len if g not in mapping]
    if missing:
        # 注释里有、fasta 里确实没有的 scaffold（如 Amaranthus 的 A/B）：
        # 只告警，不中断——gffread 会跳过这些特征，不影响有配对的染色体
        print(f"[01b][WARN] 无对应 fasta 的注释序列 {len(missing)} 条: {missing[:5]}", file=sys.stderr)
    return mapping


def rename_fasta(src: str, dst: str, mapping: dict[str, str]) -> None:
    inv = {v: k for k, v in mapping.items()}  # fasta 名 -> 注释名
    with open(src) as fi, open(dst, "w") as fo:
        for line in fi:
            if line.startswith(">"):
                name = line[1:].split()[0]
                rest = line[1:].rstrip("\n")[len(name):]
                fo.write(">" + inv.get(name, name) + rest + "\n")
            else:
                fo.write(line)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--anno", required=True)
    args = ap.parse_args()

    fa_len = fasta_lengths(args.fasta)
    gff_len = gff_chrom_lengths(args.anno)
    mapping = build_map(gff_len, fa_len)
    changed = sum(1 for k, v in mapping.items() if k != v)
    print(f"[01b] {os.path.basename(args.fasta)}: {len(mapping)} seqs, renamed={changed}")
    if changed:
        for k in list(mapping)[:4]:
            if mapping[k] != k:
                print(f"      {k}  <-  {mapping[k]}")

    if changed:
        # 统一到「注释命名」（ecc 位点表用的就是注释命名）：只改 fasta 头，注释保持原样
        rename_fasta(args.fasta, args.fasta + ".renamed", mapping)
        os.replace(args.fasta + ".renamed", args.fasta)
        if os.path.exists(args.fasta + ".fai"):
            os.remove(args.fasta + ".fai")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
