#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Cross-sample deduplication of the engine tables (one file per engine; 8 engines).

Key: (species, haplotype, chrom, start, end, strand) with the strand rules of
eccDatabase.md 4.2 (strand-less engines CIRCexplorer2, CircleFinder, ecc_finder
and CircleMap are written as '.').

Rows with chrom == multi or without valid coordinates (end <= start) are not
part of this locus table; their counts are logged per engine.

For each locus:
  n_samples      distinct samples
  n_records      rows collapsed
  support_max/min/sum
  every other engine column: kept when identical across all member rows,
  otherwise NA (cross-sample differences are not retained).
"""
from __future__ import print_function

import argparse
import gzip
import os
import subprocess
import sys
import tempfile

ENGINES = ["CIRCexplorer2", "CircleFinder", "find_circ", "CircleSeeker", "FLEd", "Flye", "ecc_finder", "CircleMap"]
NO_STRAND = {"CIRCexplorer2", "CircleFinder", "ecc_finder", "CircleMap"}
KEY = ["species", "haplotype", "chrom", "start", "end", "strand"]
SKIP = set(KEY + ["sample", "support"])


def clean_strand(value):
    text = (value or "").strip()
    return text if text in ("+", "-") else "."


def to_int(text):
    try:
        return int(float(text))
    except (TypeError, ValueError):
        return None


def process(engine, data_dir, out_dir, tmp_dir):
    path = os.path.join(data_dir, engine + ".tsv.gz")
    if not os.path.exists(path):
        print("missing", path, flush=True)
        return
    tmp_path = os.path.join(tmp_dir, engine + ".sorted_input.tsv")
    header = None
    cols = []
    n_in = n_skip = 0
    with gzip.open(path, "rt") as fin, open(tmp_path, "wt") as fout:
        header = fin.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        cols = [c for c in header if c not in SKIP and c not in ("record_type",)]
        keep = KEY + ["sample", "support"] + cols
        for line in fin:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(header):
                n_skip += 1
                continue
            if engine == "find_circ" and f[idx["record_type"]] == "linear":
                n_skip += 1
                continue
            start = to_int(f[idx["start"]])
            end = to_int(f[idx["end"]])
            chrom = f[idx["chrom"]]
            if start is None or end is None or end <= start or chrom in ("multi", "NA", ""):
                n_skip += 1
                continue
            row = [
                f[idx["species"]], f[idx["haplotype"]], chrom, str(start), str(end),
                "." if engine in NO_STRAND else clean_strand(f[idx["strand"]]),
                f[idx["sample"]], f[idx["support"]],
            ]
            row.extend(f[idx[c]] for c in cols)
            fout.write("\t".join(row) + "\n")
            n_in += 1

    sorted_path = tmp_path + ".sorted"
    print(engine, "rows", n_in, "skipped", n_skip, "sorting", flush=True)
    with open(sorted_path, "wt") as dst:
        subprocess.check_call([
            "sort", "-t", "\t", "-k1,1", "-k2,2", "-k3,3", "-k4,4n", "-k5,5n", "-k6,6",
            "-S", "4G", tmp_path,
        ], stdout=dst)
    os.unlink(tmp_path)

    out_path = os.path.join(out_dir, engine + ".cross_sample_dedup.tsv.gz")
    out_header = (["engine"] + KEY +
                  ["n_samples", "n_records", "support_max", "support_min", "support_sum"] +
                  [c for c in cols])
    n_loci = 0
    with open(sorted_path, "rt") as fin, gzip.open(out_path, "wt", compresslevel=6) as fout:
        fout.write("\t".join(out_header) + "\n")
        cur_key = None
        first = None
        same = None
        samples = set()
        n = 0
        sup_min = None
        sup_max = None
        sup_sum = 0.0

        def emit():
            if cur_key is None:
                return
            out = [engine] + list(cur_key) + [
                str(len(samples)), str(n),
                "NA" if sup_max is None else "%.6g" % sup_max,
                "NA" if sup_min is None else "%.6g" % sup_min,
                "%.6g" % sup_sum,
            ]
            for j, value in enumerate(first):
                out.append(value if same[j] else "NA")
            fout.write("\t".join(out) + "\n")

        for line in fin:
            f = line.rstrip("\n").split("\t")
            key = tuple(f[:6])
            if key != cur_key:
                emit()
                cur_key = key
                n_loci += 1
                first = f[8:]
                same = [True] * len(first)
                samples = set()
                n = 0
                sup_min = sup_max = None
                sup_sum = 0.0
            samples.add(f[6])
            n += 1
            s = f[7]
            if s not in ("NA", ""):
                try:
                    v = float(s)
                    if sup_min is None or v < sup_min:
                        sup_min = v
                    if sup_max is None or v > sup_max:
                        sup_max = v
                    sup_sum += v
                except ValueError:
                    pass
            payload = f[8:]
            for j in range(min(len(payload), len(same))):
                if same[j] and payload[j] != first[j]:
                    same[j] = False
        emit()
    os.unlink(sorted_path)
    print(engine, "loci", n_loci, "->", out_path, flush=True)


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--tmp-dir", default="")
    ap.add_argument("--engines", default=",".join(ENGINES))
    args = ap.parse_args()

    if not os.path.isdir(args.out_dir):
        os.makedirs(args.out_dir)
    tmp_dir = args.tmp_dir or tempfile.mkdtemp(prefix="dedup.", dir=args.out_dir)
    if not os.path.isdir(tmp_dir):
        os.makedirs(tmp_dir)
    for engine in [e for e in args.engines.split(",") if e]:
        process(engine, args.data_dir, args.out_dir, tmp_dir)
    print("done", flush=True)


if __name__ == "__main__":
    sys.exit(main())
