#!/usr/bin/env python3
"""08_merge_summary.py -- build the segment-level main table and summaries.

Usage: 08_merge_summary.py --species Arabidopsis_thaliana [--species ...]

Reads (stage A only, never *_annotated.tsv.gz):
  work/segments/<gkey>.tsv
  in/ecc_breakpoints/_meta/<gkey>.tsv.gz
  work/overlap/<gkey>_loci.tsv, _samples_open.tsv, _observed.tsv
  work/signals/<gkey>_loci.tsv, _bp_ndr.tsv
  work/perm/<gkey>.tsv
  work/homer/<gkey>_top_motif.tsv   (optional)

Writes:
  out/<gkey>_atac.tsv.gz
  out/summary_species_atac.tsv
  out/summary_class_atac.tsv
  out/enrichment_stats.tsv
"""
from __future__ import annotations

import argparse
import csv
import glob
import gzip
import hashlib
import math
import os
import sys
from collections import defaultdict

import numpy as np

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
csv.field_size_limit(sys.maxsize)

HEADER = [
    "genome_key", "engine", "sample", "haplotype", "parent_id", "segment_index",
    "n_segments", "chrom", "start", "end", "strand", "uid", "ecc_class",
    "contig_count", "copy_number", "engines",
    "Annotation", "Distance to TSS", "Nearest PromoterID", "repeat_hit", "anno_status",
    "atac_peak_overlap", "atac_peak_ids", "atac_signal_mean", "atac_signal_max",
    "atac_open_state", "atac_n_samples_open",
    "breakpoint_fold_enrichment", "breakpoint_p_value", "ndr_flag", "motif_top",
]
ANN_COLS = ["Annotation", "Distance to TSS", "Nearest PromoterID", "repeat_hit", "anno_status"]


def md5_16(s):
    return hashlib.md5(s.encode()).hexdigest()[:16]


def load_meta(gkey):
    path = os.path.join(ROOT, "in", "ecc_breakpoints", "_meta", f"{gkey}.tsv.gz")
    meta = {}
    counts = defaultdict(int)
    with gzip.open(path, "rt", newline="") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        for row in r:
            meta[row["uid"]] = (row["ecc_class"], row["n_segments"],
                                row["contig_count"], row["copy_number"], row["engines"])
            counts[row["ecc_class"]] += 1
    return meta, counts


def load_loci_overlap(gkey):
    path = os.path.join(ROOT, "work", "overlap", f"{gkey}_loci.tsv")
    ov = {}
    if not os.path.exists(path):
        return ov
    with open(path, newline="") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        for row in r:
            ov[row["uid"]] = (row["n_peaks"], row["peak_ids"])
    return ov


def load_samples_open(gkey):
    path = os.path.join(ROOT, "work", "overlap", f"{gkey}_samples_open.tsv")
    so = {}
    if not os.path.exists(path):
        return so
    with open(path, newline="") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        for row in r:
            so[row["uid"]] = (row["n_samples_open"], row["sample_ids"])
    return so


def load_signals(gkey):
    path = os.path.join(ROOT, "work", "signals", f"{gkey}_loci.tsv")
    sig = {}
    means = []
    with open(path, newline="") as fh:
        r = csv.reader(fh, delimiter="\t")
        next(r)
        for uid, m, x in r:
            fm = float(m) if m != "NA" else math.nan
            fx = float(x) if x != "NA" else math.nan
            sig[uid] = (fm, fx)
            if math.isfinite(fm):
                means.append(fm)
    q75 = float(np.percentile(np.asarray(means, dtype=np.float64), 75)) if means else math.nan
    return sig, q75


def load_ndr_true(gkey):
    path = os.path.join(ROOT, "work", "signals", f"{gkey}_bp_ndr.tsv")
    s = set()
    if not os.path.exists(path):
        return s
    with open(path, newline="") as fh:
        r = csv.reader(fh, delimiter="\t")
        next(r)
        for bp, _c, _f, flag in r:
            if flag == "TRUE":
                s.add(bp)
    return s


def load_enrichment(gkey):
    path = os.path.join(ROOT, "work", "perm", f"{gkey}.tsv")
    d = {}
    if not os.path.exists(path):
        return d
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            if row["window_spec"] == "500":
                d[row["ecc_class"]] = (row["fold"], row["p_value"])
    return d


def load_motif(gkey):
    path = os.path.join(ROOT, "work", "homer", f"{gkey}_top_motif.tsv")
    d = {}
    if not os.path.exists(path):
        return d
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            d[row["ecc_class"]] = row["motif_top"]
    return d


def fmt(x, nd=4):
    return f"{x:.{nd}f}" if isinstance(x, float) and math.isfinite(x) else "NA"


def process(gkey):
    print(f"[08] {gkey}: loading", flush=True)
    meta, class_counts = load_meta(gkey)
    ov = load_loci_overlap(gkey)
    so = load_samples_open(gkey)
    sig, q75 = load_signals(gkey)
    ndr = load_ndr_true(gkey)
    enr = load_enrichment(gkey)
    motif = load_motif(gkey)
    print(f"[08] {gkey}: uids={len(meta)} overlap={len(ov)} open_any={len(so)} "
          f"ndr_true={len(ndr)} q75={q75:.4f}", flush=True)

    seg_path = os.path.join(ROOT, "work", "segments", f"{gkey}.tsv")
    out_path = os.path.join(ROOT, "out", f"{gkey}_atac.tsv.gz")

    n_rows = 0
    n_ov = 0
    s_sig = 0.0
    n_sig = 0
    cls_rows = defaultdict(int)
    cls_ov = defaultdict(int)
    cls_sig = defaultdict(float)
    cls_nsig = defaultdict(int)
    seen_cls = defaultdict(set)

    with open(seg_path, newline="") as fin, \
            gzip.open(out_path, "wt", newline="") as fout:
        r = csv.reader(fin, delimiter="\t")
        header = next(r)
        idx = {c: i for i, c in enumerate(header)}
        w = csv.writer(fout, delimiter="\t", lineterminator="\n")
        w.writerow(HEADER)
        for row in r:
            uid = row[idx["uid"]]
            chrom = row[idx["chrom"]]
            start = row[idx["start"]]
            end = row[idx["end"]]
            end_i = int(end)
            m = meta.get(uid)
            if m is None:
                cls, engines, cc, cn = "NA", "", "NA", "NA"
            else:
                cls, _nseg, cc, cn, engines = m

            o = ov.get(uid)
            n_peaks = int(o[0]) if o else 0
            peak_ids = o[1] if o else ""
            overlap = "true" if n_peaks > 0 else "false"

            s = so.get(uid)
            n_open = int(s[0]) if s else 0

            sg = sig.get(uid)
            mean = sg[0] if sg else math.nan
            mx = sg[1] if sg else math.nan
            if not math.isfinite(mean):
                state = "NA"
            elif mean >= q75:
                state = "open"
            else:
                state = "closed"

            bp1 = md5_16(f"{chrom}:{start}")
            bp2 = md5_16(f"{chrom}:{end_i - 1}") if end_i != int(start) else bp1
            ndr_flag = "TRUE" if (bp1 in ndr or bp2 in ndr) else "FALSE"

            fold, pval = enr.get(cls, ("NA", "NA"))
            top = motif.get(cls) or motif.get("all") or "NA"

            w.writerow([
                row[idx["genome_key"]], row[idx["engine"]], row[idx["sample"]],
                row[idx["haplotype"]], row[idx["parent_id"]], row[idx["segment_index"]],
                row[idx["n_segments"]], chrom, start, end, row[idx["strand"]], uid,
                cls, cc, cn, engines,
                "NA", "NA", "NA", "NA", "NA",
                overlap, peak_ids, fmt(mean), fmt(mx), state, n_open,
                fold, pval, ndr_flag, top,
            ])
            n_rows += 1
            cls_rows[cls] += 1
            if row[idx["status"]] == "ok":
                seen_cls[cls].add(uid)
            if n_peaks > 0:
                n_ov += 1
                cls_ov[cls] += 1
            if math.isfinite(mean):
                s_sig += mean
                n_sig += 1
                cls_sig[cls] += mean
                cls_nsig[cls] += 1
            if n_rows % 2_000_000 == 0:
                print(f"[08] {gkey}: {n_rows} rows", flush=True)

    print(f"[08] {gkey}: wrote {n_rows} rows -> {out_path}", flush=True)

    all_enr = enr.get("all", ("NA", "NA"))
    n_loci_nuclear = sum(len(s) for s in seen_cls.values())
    sp_row = [gkey, n_rows, n_loci_nuclear,
              fmt(n_ov / n_rows, 4) if n_rows else "NA",
              fmt(s_sig / n_sig) if n_sig else "NA",
              all_enr[0], all_enr[1], len([c for c in seen_cls if seen_cls[c]])]
    update_summary(os.path.join(FIG, "summary_species_atac.tsv"),
                   ["genome_key", "n_segments_rows", "n_loci", "loci_overlap_rate",
                    "mean_signal", "fold_bp_500", "p_bp_500", "n_class"],
                   [sp_row], key_cols=(0,))

    cls_rows_out = []
    for cls in sorted(cls_rows):
        e = enr.get(cls, ("NA", "NA"))
        cls_rows_out.append([
            gkey, cls, cls_rows[cls], len(seen_cls[cls]),
            fmt(cls_ov[cls] / cls_rows[cls], 4) if cls_rows[cls] else "NA",
            e[0], e[1],
            fmt(cls_sig[cls] / cls_nsig[cls]) if cls_nsig[cls] else "NA",
        ])
    update_summary(os.path.join(FIG, "summary_class_atac.tsv"),
                   ["genome_key", "ecc_class", "n_segments_rows", "n_loci",
                    "loci_overlap_rate", "fold_bp_500", "p_bp_500", "mean_signal"],
                   cls_rows_out, key_cols=(0, 1))

    merge_enrichment()


def update_summary(path, header, rows, key_cols):
    old = []
    if os.path.exists(path):
        with open(path, newline="") as fh:
            old = list(csv.reader(fh, delimiter="\t"))
    if old and old[0] == header:
        new_keys = {tuple(str(x[i]) for i in key_cols) for x in rows}
        body = [r for r in old[1:]
                if r and tuple(r[i] for i in key_cols) not in new_keys]
    else:
        body = []
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(header)
        w.writerows(body + rows)


def merge_enrichment():
    files = sorted(glob.glob(os.path.join(ROOT, "work", "perm", "*.tsv")))
    if not files:
        return
    out = os.path.join(FIG, "enrichment_stats.tsv")
    with open(out, "w", newline="") as fo:
        w = None
        for f in files:
            with open(f, newline="") as fi:
                r = csv.reader(fi, delimiter="\t")
                h = next(r)
                if w is None:
                    w = csv.writer(fo, delimiter="\t", lineterminator="\n")
                    w.writerow(h)
                for row in r:
                    w.writerow(row)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--species", action="append", required=True)
    args = ap.parse_args()
    os.makedirs(os.path.join(ROOT, "out"), exist_ok=True)
    for gkey in args.species:
        process(gkey)


if __name__ == "__main__":
    main()
