#!/usr/bin/env python3
"""17_make_class_points.py -- 按注释分类抽取 ecc 断点（每个类别 <=5000 个 1 bp 位点）。

输入：out/{genome_key}_atac.tsv.gz（uid -> Annotation 类别）
      in/ecc_beds/{genome_key}.bed（BED6，uid 在第 4 列）
输出：work/bpclass/{genome_key}_{tag}.bed（BED3，1 bp 断点，去重后水塘抽样）
tag: all / promoter_TSS / UTR5 / exon / intron / UTR3 / TTS / Intergenic
"""
from __future__ import annotations

import argparse
import csv
import gzip
import os
import random
from collections import defaultdict

ROOT = os.environ.get("ECCATAC_ROOT", "/home/siyangming/PlanteccDNADB/eccATAC")

TAGS = {
    "promoter-TSS": "promoter_TSS",
    "5' UTR": "UTR5",
    "exon": "exon",
    "intron": "intron",
    "3' UTR": "UTR3",
    "TTS": "TTS",
    "Intergenic": "Intergenic",
}


def anno_class(x):
    if not x:
        return "NA"
    return x.split(" (", 1)[0].strip() or "NA"


class Reservoir:
    def __init__(self, k, seed):
        self.k = k
        self.n = 0
        self.items = []
        self.rng = random.Random(seed)

    def add(self, item):
        self.n += 1
        if len(self.items) < self.k:
            self.items.append(item)
        else:
            j = self.rng.randrange(self.n)
            if j < self.k:
                self.items[j] = item


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--species", required=True)
    ap.add_argument("--k", type=int, default=5000)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()
    gkey = args.species

    cls_of = {}
    tab = os.path.join(ROOT, "out", f"{gkey}_atac.tsv.gz")
    with gzip.open(tab, "rt") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            uid = row["uid"]
            if uid in cls_of:
                continue
            cls_of[uid] = anno_class(row.get("Annotation", ""))

    beds = {tag: Reservoir(args.k, args.seed + i) for i, tag in enumerate(["all"] + list(TAGS.values()))}
    n_loci = 0
    with open(os.path.join(ROOT, "in/ecc_beds", f"{gkey}.bed")) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                continue
            chrom, start, end, uid = f[0], int(f[1]), int(f[2]), f[3]
            tag = TAGS.get(cls_of.get(uid, "NA"))
            if tag is None:
                continue
            n_loci += 1
            pts = [(chrom, start, start + 1)]
            if end - 1 > start:
                pts.append((chrom, end - 1, end))
            for p in pts:
                beds["all"].add(p)
                beds[tag].add(p)

    outdir = os.path.join(ROOT, "work/bpclass")
    os.makedirs(outdir, exist_ok=True)
    for tag, rs in beds.items():
        path = os.path.join(outdir, f"{gkey}_{tag}.bed")
        with open(path, "w") as fh:
            for c, s, e in rs.items:
                fh.write(f"{c}\t{s}\t{e}\n")
        print(f"[17] {gkey} {tag}: total={rs.n} sampled={len(rs.items)}")
    print(f"[17] {gkey}: loci used={n_loci}, classes={len([t for t in beds if t != 'all' and beds[t].n])}")


if __name__ == "__main__":
    main()
