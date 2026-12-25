#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Joint (dStart x dEnd) offset matrix between two engine dedup tables.

Input : dedup_cross_sample/<Engine>.cross_sample_dedup.tsv.gz (sorted by
        species, haplotype, chrom, start, end)
Pairs : same species + haplotype + chrom, intervals overlap (> 0 bp) and,
        optionally, length ratio >= --min-len-ratio (default 0.8).
Sign  : dStart = start_B - start_A, dEnd = end_B - end_A (A/B in the order
        given on --pairs).
Output: cross_engine_offset_matrix.tsv (pair, dstart, dend, n_pairs)
"""
from __future__ import print_function

import argparse
import gzip
import os
import sys
from collections import defaultdict

BINS = ["-1", "0", "+1", "other"]


def bin_of(value):
    if value == -1:
        return 0
    if value == 0:
        return 1
    if value == 1:
        return 2
    return 3


def load_bucket(path, bucket):
    """Yield (start, end) rows for consecutive buckets from a dedup table."""
    with gzip.open(path, "rt") as handle:
        header = handle.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        key_i = (idx["species"], idx["haplotype"], idx["chrom"])
        cur = None
        rows = []
        for line in handle:
            f = line.rstrip("\n").split("\t")
            key = (f[key_i[0]], f[key_i[1]], f[key_i[2]])
            if cur is not None and key != cur:
                yield cur, rows
                rows = []
            cur = key
            rows.append((int(f[idx["start"]]), int(f[idx["end"]])))
        if cur is not None:
            yield cur, rows


def matrix_for_pair(path_a, path_b, min_len_ratio, min_ro):
    """Stream both tables bucket by bucket and accumulate the 4x4 matrix."""
    mat = [[0] * 4 for _ in range(4)]
    total = 0
    gen_a = load_bucket(path_a, None)
    gen_b = load_bucket(path_b, None)
    try:
        ka, a_rows = next(gen_a)
    except StopIteration:
        return mat, 0
    try:
        kb, b_rows = next(gen_b)
    except StopIteration:
        return mat, 0
    while True:
        if ka < kb:
            try:
                ka, a_rows = next(gen_a)
                continue
            except StopIteration:
                break
        if kb < ka:
            try:
                kb, b_rows = next(gen_b)
                continue
            except StopIteration:
                break
        # same bucket
        pairs = overlap_pairs(a_rows, b_rows, min_len_ratio, min_ro)
        for ds, de in pairs:
            mat[bin_of(ds)][bin_of(de)] += 1
            total += 1
        try:
            ka, a_rows = next(gen_a)
        except StopIteration:
            break
        try:
            kb, b_rows = next(gen_b)
        except StopIteration:
            break
    return mat, total


def overlap_pairs(a_rows, b_rows, min_len_ratio, min_ro):
    """Yield (dStart, dEnd) for A/B pairs with RO >= min_ro.

    B is indexed by bit-length class; ratios in [t, 1/t] (t >= 0.5) only need
    the same or adjacent class, which keeps long A from scanning tiny B.
    """
    from bisect import bisect_left, bisect_right
    from collections import defaultdict
    a_rows.sort()
    b_rows.sort()
    classes = defaultdict(lambda: ([], []))
    for sb, eb in b_rows:
        lb = eb - sb
        if lb <= 0:
            continue
        k = lb.bit_length()
        classes[k][0].append(sb)
        classes[k][1].append(eb)
    for starts, ends in classes.values():
        # b_rows was sorted by start, append keeps each class sorted by start
        pass
    t = min_ro
    for sa, ea in a_rows:
        la = ea - sa
        if la <= 0:
            continue
        ka = la.bit_length()
        pad = int(la * (1.0 - t) / t) + 2 if t > 0 else 0
        for k in (ka - 1, ka, ka + 1):
            bucket = classes.get(k)
            if bucket is None:
                continue
            b_starts, b_ends = bucket
            lo = bisect_left(b_starts, sa - pad)
            hi = bisect_right(b_starts, sa + pad)
            for j in range(lo, hi):
                sb = b_starts[j]
                eb = b_ends[j]
                lb = eb - sb
                if min_len_ratio > 0:
                    short, long_ = (la, lb) if la <= lb else (lb, la)
                    if short < min_len_ratio * long_:
                        continue
                if t > 0:
                    inter = (ea if ea < eb else eb) - (sa if sa > sb else sb)
                    if inter < t * la or inter < t * lb:
                        continue
                yield (sb - sa, eb - ea)


def main():
    data_root = os.environ.get("ECCDB_ROOT", "/home/siyangming/PlanteccDNADB/eccDatabase")
    ap = argparse.ArgumentParser()
    ap.add_argument("--dir", default=os.path.join(data_root, "out", "dedup_cross_sample"))
    ap.add_argument("--pairs", default=(
        "CIRCexplorer2:CircleFinder,"
        "CIRCexplorer2:find_circ,"
        "CircleFinder:find_circ,"
        "FLEd:Flye"))
    ap.add_argument("--min-len-ratio", type=float, default=0.0)
    ap.add_argument("--min-ro", type=float, default=0.8)
    ap.add_argument("--out", default=os.path.join(data_root, "out", "merged", "cross_engine_offset_matrix.tsv"))
    args = ap.parse_args()

    rows = []
    for text in args.pairs.split(","):
        a, b = text.split(":")
        pa = os.path.join(args.dir, a + ".cross_sample_dedup.tsv.gz")
        pb = os.path.join(args.dir, b + ".cross_sample_dedup.tsv.gz")
        if not (os.path.exists(pa) and os.path.exists(pb)):
            print("missing", pa, pb, flush=True)
            continue
        print("pair", a, "x", b, flush=True)
        mat, total = matrix_for_pair(pa, pb, args.min_len_ratio, args.min_ro)
        print("  pairs", total, flush=True)
        for i, ds in enumerate(BINS):
            for j, de in enumerate(BINS):
                rows.append((a + ";" + b, ds, de, mat[i][j]))

    with open(args.out, "wt") as out:
        out.write("engine_pair\tdstart\tdend\tn_pairs\n")
        for r in rows:
            out.write("%s\t%s\t%s\t%d\n" % r)
    print("done", args.out, flush=True)


if __name__ == "__main__":
    sys.exit(main())
