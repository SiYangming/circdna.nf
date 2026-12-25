#!/usr/bin/env python3
"""08_te_dominant_class.py -- dominant RepeatMasker TE class per ecc locus.

A locus (<= --max-len bp) is assigned the TE class with the largest bp overlap
against the repeat annotation (same rule as eccATAC/scripts/15_te_atac.py).
Loci without any overlap -> "nonTE"; loci longer than --max-len are not
classified and counted as ">1Mb (excluded)" (a single class is not meaningful
for multi-contig Flye assemblies and their intersect would explode).

Outputs
  <out>.uid_te_class.tsv.gz   uid, te_class, te_bp, te_frac
  <out>.composition.tsv       genome_key, te_class, n_loci (tidy counts, includes
                              nonTE and ">1Mb (excluded)")

Works on cmnode (Oryza, bed4 from repeats_para) and lab65 (gff Note= based).
"""
from __future__ import annotations

import argparse
import gzip
import os
import re
import subprocess
import sys
from urllib.parse import unquote

NOTE_RE = re.compile(r"Note=([^;\s]+)")


def build_te_bed_from_gff(gff: str, tmp: str) -> str:
    opener = gzip.open if gff.endswith(".gz") else open
    with opener(gff, "rt") as fi, open(tmp, "w") as fo:
        for line in fi:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "repeat_region":
                continue
            m = NOTE_RE.search(p[8])
            cls = unquote(m.group(1)) if m else "unknown"
            fo.write(f"{p[0]}\t{int(p[3]) - 1}\t{p[4]}\t{cls}\n")
    return tmp


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genome-key", required=True)
    ap.add_argument("--ecc-bed", required=True)
    g = ap.add_mutually_exclusive_group(required=True)
    g.add_argument("--te-bed", help="BED4 chrom,start,end,class (already mapped)")
    g.add_argument("--te-gff", help="RepeatMasker GFF3 (.gz) with Note=<class>")
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--max-len", type=int, default=1_000_000)
    ap.add_argument("--bedtools", default="bedtools")
    args = ap.parse_args()

    d = os.path.dirname(os.path.abspath(args.out_prefix))
    os.makedirs(d, exist_ok=True)

    te_bed = args.te_bed
    tmp_te = None
    if te_bed is None:
        tmp_te = args.out_prefix + ".te.bed.tmp"
        print(f"[08] {args.genome_key}: building te.bed from {args.te_gff}", flush=True)
        te_bed = build_te_bed_from_gff(args.te_gff, tmp_te)

    tmp_bed = args.out_prefix + ".small.bed.tmp"
    total = 0
    n_excluded = 0
    with open(args.ecc_bed) as fi, open(tmp_bed, "w") as fo:
        for line in fi:
            p = line.rstrip("\n").split("\t")
            if len(p) < 4:
                continue
            total += 1
            s, e = int(p[1]), int(p[2])
            if e - s > args.max_len:
                n_excluded += 1
                continue
            fo.write(f"{p[0]}\t{s}\t{e}\t{p[3]}\n")
    print(f"[08] {args.genome_key}: total={total} <=maxlen={total - n_excluded} "
          f"excluded_long={n_excluded}", flush=True)

    proc = subprocess.Popen([args.bedtools, "intersect", "-a", tmp_bed, "-b", te_bed,
                             "-wa", "-wb"], stdout=subprocess.PIPE, text=True)
    best = {}
    nrows = 0
    for line in proc.stdout:
        p = line.rstrip("\n").split("\t")
        if len(p) < 8:
            continue
        uid = p[3]
        cls = p[7]
        ov = min(int(p[2]), int(p[6])) - max(int(p[1]), int(p[5]))
        if ov <= 0:
            continue
        nrows += 1
        acc = best.get(uid)
        if acc is None:
            acc = best[uid] = {}
        acc[cls] = acc.get(cls, 0) + ov
    rc = proc.wait()
    if rc != 0:
        raise SystemExit(f"bedtools intersect failed rc={rc}")
    print(f"[08] {args.genome_key}: overlaps={nrows} uids_with_te={len(best)}", flush=True)

    out_uid = args.out_prefix + ".uid_te_class.tsv.gz"
    counts = {}
    with open(tmp_bed) as fi, gzip.open(out_uid, "wt") as fo:
        fo.write("uid\tte_class\tte_bp\tte_frac\n")
        for line in fi:
            p = line.rstrip("\n").split("\t")
            uid = p[3]
            length = max(int(p[2]) - int(p[1]), 1)
            acc = best.get(uid)
            if not acc:
                fo.write(f"{uid}\tnonTE\t0\t0\n")
                counts["nonTE"] = counts.get("nonTE", 0) + 1
            else:
                c, bp = max(acc.items(), key=lambda kv: (kv[1], kv[0]))
                fo.write(f"{uid}\t{c}\t{bp}\t{bp / length:.4f}\n")
                counts[c] = counts.get(c, 0) + 1
    os.remove(tmp_bed)
    if tmp_te:
        os.remove(tmp_te)

    comp = args.out_prefix + ".composition.tsv"
    with open(comp, "w") as fo:
        fo.write("genome_key\tte_class\tn_loci\n")
        for c, n in sorted(counts.items(), key=lambda kv: -kv[1]):
            fo.write(f"{args.genome_key}\t{c}\t{n}\n")
        fo.write(f"{args.genome_key}\t>1Mb (excluded)\t{n_excluded}\n")
    print(f"[08] {args.genome_key}: wrote {out_uid} and {comp}", flush=True)


if __name__ == "__main__":
    main()
