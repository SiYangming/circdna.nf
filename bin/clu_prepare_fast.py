#!/usr/bin/env python3
"""Fast drop-in replacement for ECCsplorer clu_prepare.py.

Same CLI / semantics as the original (optimal read length by cumulative base
loss, optional random subsampling, TR/CO prefixed interlaced FASTA), but reads
FASTQ/FASTA line-by-line with the stdlib gzip module instead of Bio.SeqIO.
Bio.SeqIO spends hours on multi-GB gzipped FASTQ files.
"""

import argparse
import bisect
import gzip
import math
import os
import sys

import numpy as np


def open_text(path):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path, "r")


def iter_records(path):
    """Yield (id, seq) for fastq/fasta (gzip supported)."""
    with open_text(path) as f:
        line = f.readline()
        if not line:
            return
        if line.startswith("@"):
            while line:
                seq = f.readline().rstrip("\n")
                f.readline()
                f.readline()
                rid = line[1:].split(None, 1)[0] if len(line) > 1 else ""
                yield rid, seq
                line = f.readline()
        else:
            rid = None
            parts = []
            for line in f:
                if line.startswith(">"):
                    if rid is not None:
                        yield rid, "".join(parts)
                    rid = line[1:].split(None, 1)[0]
                    parts = []
                else:
                    parts.append(line.rstrip("\n"))
            if rid is not None:
                yield rid, "".join(parts)


def scan_lengths(path):
    """Return ({length: count}, n_records)."""
    hist = {}
    n = 0
    for _rid, seq in iter_records(path):
        l = len(seq)
        hist[l] = hist.get(l, 0) + 1
        n += 1
    return hist, n


def best_read_length(hist):
    """argmin over L of sum_{l<L} l + sum_{l>L} (l - L)."""
    if not hist:
        raise ValueError("No reads found")
    ks = sorted(hist)
    prefix_c = [0]
    prefix_b = [0]
    for l in ks:
        c = hist[l]
        prefix_c.append(prefix_c[-1] + c)
        prefix_b.append(prefix_b[-1] + l * c)
    total_c = prefix_c[-1]
    total_b = prefix_b[-1]
    best_len = 1
    best_lost = None
    for L in range(1, ks[-1] + 3):
        i = bisect.bisect_left(ks, L)
        j = bisect.bisect_right(ks, L)
        lost = prefix_b[i] + (total_b - prefix_b[j]) - L * (total_c - prefix_c[j])
        if best_lost is None or lost < best_lost:
            best_lost = lost
            best_len = L
    return int(best_len)


def prexing_reads(r1, r2, prefix, best_len, n_use, seed, total_r1):
    rng = np.random.default_rng(seed)
    pick = set(rng.choice(total_r1, size=n_use, replace=False).tolist())
    tmp = "REPEATEXPLORER_%s.fa.tmp" % prefix
    i = 0
    with open(tmp, "w") as out:
        for (id1, s1), (id2, s2) in zip(iter_records(r1), iter_records(r2)):
            if len(s1) >= best_len and len(s2) >= best_len:
                if i in pick:
                    out.write(">%s_%s_#0/1\n%s\n" % (prefix, id1, s1[:best_len]))
                    out.write(">%s_%s_#0/2\n%s\n" % (prefix, id2, s2[:best_len]))
                i += 1
    return tmp


def main():
    parser = argparse.ArgumentParser(description="Prepare reads for RepeatExplorer2 clustering")
    parser.add_argument("--r1", required=True)
    parser.add_argument("--r2", required=True)
    parser.add_argument("--c1", default=None)
    parser.add_argument("--c2", default=None)
    parser.add_argument("--pre_a", default="TR")
    parser.add_argument("--pre_b", default="CO")
    parser.add_argument("--out", required=True)
    parser.add_argument("--read-count", type=str, default=None)
    parser.add_argument("--genome-size", type=int, default=None)
    parser.add_argument("--seed", type=int, default=12)
    args = parser.parse_args()

    read_sets = [[args.r1, args.r2, args.pre_a]]
    if args.c1 and args.c2:
        read_sets.append([args.c1, args.c2, args.pre_b])

    hists = {}
    counts = {}
    for rs in read_sets:
        for p in (rs[0], rs[1]):
            h, n = scan_lengths(p)
            if n == 0:
                raise ValueError("No reads found in %s" % p)
            hists[p] = h
            counts[p] = n

    all_best = []
    for rs in read_sets:
        all_best.append(best_read_length(hists[rs[0]]))
        all_best.append(best_read_length(hists[rs[1]]))
    best_len = min(all_best)
    print("Optimal usable read length: %dbp" % best_len, file=sys.stderr)

    max_use = min(min(counts[rs[0]], counts[rs[1]]) for rs in read_sets)
    if max_use == 0:
        sys.exit("Read count is 0. Cannot prepare reads for clustering.")
    if args.read_count == "auto":
        if not args.genome_size:
            sys.exit("--read-count auto requires --genome-size")
        n_use = int(math.floor(args.genome_size * 0.1 / best_len))
    elif args.read_count:
        n_use = int(args.read_count)
    else:
        n_use = max_use
    n_use = min(n_use, max_use)
    print("Using %d paired-end reads @ %dbp" % (n_use, best_len), file=sys.stderr)

    temps = []
    for rs in read_sets:
        temps.append(prexing_reads(rs[0], rs[1], rs[2], best_len, n_use, args.seed, counts[rs[0]]))
    with open(args.out, "w") as out:
        for t in temps:
            with open(t, "r") as f:
                for line in f:
                    out.write(line)
            os.remove(t)
    print("Wrote %s" % args.out, file=sys.stderr)


if __name__ == "__main__":
    main()
