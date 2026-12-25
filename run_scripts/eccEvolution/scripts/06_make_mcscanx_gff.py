#!/usr/bin/env python3
"""03a_make_mcscanx_gff.py -- 生成 MCScanX 的 4 列 GFF，并保证 ID 与蛋白组一致。

关键：MCScanX 靠 gff 的 feature ID 与 BLAST 结果的 ID 对接，两边必须逐字相同。
实测各物种注释命名并不统一：
  Helianthus / Artemisia : 蛋白头是 `mRNA:xxx`，gff 里是 `xxx`
  Lycium                : gff 取到 mRNA 名（Lr01m...），蛋白是基因名（Lr01g...）
  Cryptomeria           : NCBI `rna-XXX` vs gff 的转录本 ID

做法：先读蛋白 ID 集合，再对注释里转录本/基因两层的候选 ID 生成若干规范化变体
（去掉 mRNA:/transcript:/rna-/gene- 前缀），选出与蛋白 ID 重合率最高的那一层，
把 gff 写出时直接用「蛋白那侧的写法」，从而彻底消除错配。
"""
from __future__ import annotations

import argparse
import gzip
import os
import re
from collections import defaultdict

PREFIXES = ("mrna:", "transcript:", "rna-", "gene-", "mrna-", "cds-")


def open_maybe_gz(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "rt")


def norm(x: str) -> str:
    y = x.strip()
    low = y.lower()
    for p in PREFIXES:
        if low.startswith(p):
            y = y[len(p):]
            low = y.lower()
    return y


def parse_attrs(field: str, fmt: str) -> dict[str, str]:
    out: dict[str, str] = {}
    if fmt == "gtf":
        for m in re.finditer(r'(\w+)\s+"([^"]*)"', field):
            out[m.group(1)] = m.group(2)
    else:
        for kv in field.split(";"):
            kv = kv.strip()
            if not kv or "=" not in kv:
                continue
            k, v = kv.split("=", 1)
            out[k] = v
    return out


def load_proteome_ids(path: str) -> dict[str, str]:
    """规范化 ID -> 蛋白组里的原始 ID（BLAST 输出的就是原始写法，gff 必须用它）"""
    ids: dict[str, str] = {}
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                raw = line[1:].split()[0]
                ids.setdefault(norm(raw), raw)
    return ids


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--anno", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--fmt", choices=["gtf", "gff", "gff3"], required=True)
    ap.add_argument("--proteome", required=True)
    args = ap.parse_args()

    prot = load_proteome_ids(args.proteome)
    fmt = "gtf" if args.fmt == "gtf" else "gff"
    tx: dict[str, tuple[str, int, int]] = {}
    genes: dict[str, tuple[str, int, int]] = {}
    with open_maybe_gz(args.anno) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            chrom, _s, ftype, start, end, _a, _b, _c, attr = f[:9]
            t = ftype.lower()
            a = parse_attrs(attr, fmt)
            if t in ("mrna", "transcript"):
                tid = a.get("transcript_id") or a.get("ID")
                if tid:
                    tx.setdefault(norm(tid.split(":")[-1]), (chrom, int(start), int(end)))
            elif t == "gene":
                gid = a.get("gene_id") or a.get("ID") or a.get("Name")
                if gid:
                    genes.setdefault(norm(gid.split(":")[-1]), (chrom, int(start), int(end)))

    best, best_name = 0, "none"
    for name, table in (("transcript", tx), ("gene", genes)):
        if not table:
            continue
        ov = len(set(prot) & set(table))
        if ov > best:
            best, best_name = ov, name
    table = tx if best_name == "transcript" else genes

    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    with open(args.out, "w") as fh:
        for fid, (chrom, s, e) in table.items():
            # 用蛋白组里的原始 ID，保证与 BLAST 输出逐字一致
            fh.write(f"{chrom}\t{prot.get(fid, fid)}\t{s}\t{e}\n")
    pct = 100.0 * best / max(len(prot), 1)
    print(f"[03a] {os.path.basename(args.out)}: level={best_name} "
          f"features={len(table)} matched={best}/{len(prot)} ({pct:.1f}%)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
