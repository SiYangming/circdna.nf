#!/usr/bin/env python3
"""11_annotation_tables.py -- class x annotation and repeat_hit x ATAC tables."""
from __future__ import annotations

import argparse
import csv
import gzip
import os
import sys
from collections import defaultdict

def _paths():
    d = os.path.dirname(os.path.abspath(__file__))
    for _ in range(10):
        if os.path.isdir(os.path.join(d, "03 整合草稿")) and os.path.exists(os.path.join(d, "00_theme.R")):
            break
        nd = os.path.dirname(d)
        if nd == d:
            break
        d = nd
    if os.path.isdir(os.path.join(d, "02 萃取", "eccATAC")):
        root = os.environ.get("ECCATAC_ROOT", os.path.join(d, "02 萃取", "eccATAC"))
        fig = os.environ.get("ECCATAC_FIGD", os.path.join(root, "out"))
    else:
        root = os.environ.get("ECCATAC_ROOT", "/home/siyangming/PlanteccDNADB/eccATAC")
        fig = os.environ.get("ECCATAC_FIGD", os.path.join(root, "out"))
    os.makedirs(fig, exist_ok=True)
    return root, fig


ROOT, FIG = _paths()


def nuclear_chroms(gkey):
    path = os.path.join(ROOT, "config/chrom_sizes", f"{gkey}.sizes")
    with open(path) as fh:
        return {line.split("\t")[0] for line in fh if line.strip()}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--species", action="append", required=True)
    args = ap.parse_args()

    cls_rows, rep_rows = [], []
    for gkey in args.species:
        print(f"[11] {gkey}", flush=True)
        keep = nuclear_chroms(gkey)
        seen = set()
        ca = defaultdict(int)
        rep = defaultdict(lambda: [0, 0, 0, 0.0, 0, 0])  # n, open, closed, sum, nsum, ndr
        with gzip.open(os.path.join(ROOT, "out", f"{gkey}_atac.tsv.gz"), "rt") as fh:
            r = csv.DictReader(fh, delimiter="\t")
            for row in r:
                if row["chrom"] not in keep:
                    continue
                uid = row["uid"]
                if uid in seen:
                    continue
                seen.add(uid)
                cls = row["ecc_class"]
                ann = row["Annotation"].split(" (", 1)[0].strip() or "NA"
                if ann != "NA":
                    ca[(cls, ann)] += 1
                state = row["atac_open_state"]
                rh = row["repeat_hit"]
                if rh == "NA" or state not in ("open", "closed"):
                    continue  # NA never enters the statistics
                v = rep[rh]
                v[0] += 1
                if state == "open":
                    v[1] += 1
                if row["ndr_flag"] == "TRUE":
                    v[5] += 1
                try:
                    v[3] += float(row["atac_signal_mean"])
                    v[4] += 1
                except (TypeError, ValueError):
                    pass
        for (cls, ann), n in sorted(ca.items(), key=lambda x: (x[0][0], -x[1])):
            cls_rows.append([gkey, cls, ann, n])
        for k, v in sorted(rep.items()):
            n, op, cl, ss, ns, nd = v
            rep_rows.append([gkey, k, n, f"{op / n:.4f}", f"{(n - op) / n:.4f}",
                             f"{ss / ns:.4f}" if ns else "NA",
                             f"{nd / n:.4f}" if n else "NA"])
        del seen

    with open(os.path.join(FIG, "class_annotation_summary.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["genome_key", "ecc_class", "anno_class", "n_loci"])
        w.writerows(cls_rows)
    with open(os.path.join(FIG, "repeat_hit_atac.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["genome_key", "repeat_hit", "n_loci", "open_frac", "closed_frac",
                    "mean_signal", "ndr_frac"])
        w.writerows(rep_rows)
    print("[11] done")


if __name__ == "__main__":
    main()
