#!/usr/bin/env python3
"""10_annotate_merge.py -- stage B: fill annotation columns into the main tables.

The annotated table is row-aligned with work/segments (verified every 100k rows),
so this is a positional merge. Existing ATAC columns are preserved; the five
placeholder annotation columns are replaced by eight real ones.

Outputs:
  out/<gkey>_atac.tsv.gz                 (rewritten, 34 columns)
  out/annotation_class_summary.tsv       segment/unique composition per anno_class
  out/annotation_atac_summary.tsv        unique loci: ATAC openness by anno_class / TSS bin
  out/gene_level_summary.tsv             unique loci aggregated by nearest gene
"""
from __future__ import annotations

import argparse
import csv
import gzip
import os
import sys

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

OLD_ANN = ["Annotation", "Distance to TSS", "Nearest PromoterID", "repeat_hit", "anno_status"]
NEW_ANN = ["Annotation", "Detailed Annotation", "Distance to TSS", "Nearest PromoterID",
           "Gene Name", "Gene Type", "repeat_hit", "anno_status"]
HEADER = [
    "genome_key", "engine", "sample", "haplotype", "parent_id", "segment_index",
    "n_segments", "chrom", "start", "end", "strand", "uid", "ecc_class",
    "contig_count", "copy_number", "engines",
] + NEW_ANN + [
    "atac_peak_overlap", "atac_peak_ids", "atac_signal_mean", "atac_signal_max",
    "atac_open_state", "atac_n_samples_open",
    "breakpoint_fold_enrichment", "breakpoint_p_value", "ndr_flag", "motif_top",
]


def anno_class(x):
    if not x or x == "NA":
        return "NA"
    return x.split(" (", 1)[0].strip()


def tss_bin(x):
    try:
        d = abs(float(x))
    except (TypeError, ValueError):
        return "NA"
    if d <= 1000:
        return "<=1kb"
    if d <= 5000:
        return "1-5kb"
    if d <= 10000:
        return "5-10kb"
    if d <= 50000:
        return "10-50kb"
    return ">50kb"


def first_gene(x):
    if not x or x == "NA":
        return "NA"
    return x.split(",", 1)[0].strip()


def write_summaries(class_rows, atac_rows, gene_rows):
    with open(os.path.join(FIG, "annotation_class_summary.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["genome_key", "level", "anno_class", "n", "frac"])
        w.writerows(class_rows)
    with open(os.path.join(FIG, "annotation_atac_summary.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["genome_key", "dimension", "category", "n_loci", "open_frac",
                    "closed_frac", "mean_signal"])
        w.writerows(atac_rows)
    with open(os.path.join(FIG, "gene_level_summary.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["genome_key", "gene", "n_loci", "n_open", "n_closed",
                    "open_frac", "mean_signal", "ndr_frac"])
        w.writerows(gene_rows)


def summaries_only(gkey):
    """Recompute annotation summaries from an already-merged main table."""
    tab = os.path.join(ROOT, "out", f"{gkey}_atac.tsv.gz")
    seg = os.path.join(ROOT, "work", "segments", f"{gkey}.tsv")
    cls_seg, cls_uniq, atac_cls, atac_tss = {}, {}, {}, {}
    genes, seen = {}, set()
    class_rows, atac_rows, gene_rows = [], [], []
    with open(seg, newline="") as fs, gzip.open(tab, "rt", newline="") as ft:
        rs = csv.reader(fs, delimiter="\t")
        rt = csv.DictReader(ft, delimiter="\t")
        hs = next(rs)
        si = {c: i for i, c in enumerate(hs)}
        for sr, row in zip(rs, rt):
            if sr[si["status"]] != "ok":
                continue
            cls = anno_class(row["Annotation"])
            tss = row["Distance to TSS"]
            uid = row["uid"]
            if cls != "NA":
                cls_seg[cls] = cls_seg.get(cls, 0) + 1
            if uid in seen:
                continue
            seen.add(uid)
            if cls != "NA":
                cls_uniq[cls] = cls_uniq.get(cls, 0) + 1
            state = row["atac_open_state"]
            if state not in ("open", "closed"):
                continue  # NA open state never enters the statistics
            signal = row["atac_signal_mean"]
            for key, store in ((cls, atac_cls), (tss_bin(tss), atac_tss)):
                if key == "NA":
                    continue
                v = store.setdefault(key, [0, 0, 0.0, 0])
                v[0] += 1
                if state == "open":
                    v[1] += 1
                try:
                    v[2] += float(signal); v[3] += 1
                except (TypeError, ValueError):
                    pass
            gene = first_gene(row["Gene Name"])
            if gene == "NA":
                continue
            g = genes.setdefault(gene, [0, 0, 0.0, 0, 0])
            g[0] += 1
            if state == "open":
                g[1] += 1
            if row["ndr_flag"] == "TRUE":
                g[4] += 1
            try:
                g[2] += float(signal); g[3] += 1
            except (TypeError, ValueError):
                pass
    tot_s = sum(cls_seg.values())
    for k, v in sorted(cls_seg.items(), key=lambda x: -x[1]):
        class_rows.append([gkey, "segment", k, v, f"{v / tot_s:.4f}"])
    tot_u = sum(cls_uniq.values())
    for k, v in sorted(cls_uniq.items(), key=lambda x: -x[1]):
        class_rows.append([gkey, "unique", k, v, f"{v / tot_u:.4f}"])
    for dim, store in (("anno_class", atac_cls), ("tss_bin", atac_tss)):
        for k, v in sorted(store.items(), key=lambda x: -x[1][0]):
            n_, op, ssig, nsig = v
            atac_rows.append([gkey, dim, k, n_, f"{op / n_:.4f}",
                              f"{(n_ - op) / n_:.4f}",
                              f"{ssig / nsig:.4f}" if nsig else "NA"])
    for g, v in sorted(genes.items(), key=lambda x: -x[1][1])[:5000]:
        n_, op, ssig, nsig, nd = v
        gene_rows.append([gkey, g, n_, op, n_ - op,
                          f"{op / n_:.4f}" if n_ else "NA",
                          f"{ssig / nsig:.4f}" if nsig else "NA",
                          f"{nd / n_:.4f}" if n_ else "NA"])
    print(f"[10] {gkey}: summaries from {len(seen)} unique loci", flush=True)
    return class_rows, atac_rows, gene_rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--species", action="append", required=True)
    ap.add_argument("--summaries-only", action="store_true")
    args = ap.parse_args()

    if args.summaries_only:
        all_cls, all_atac, all_gene = [], [], []
        for gkey in args.species:
            a, b, c = summaries_only(gkey)
            all_cls += a; all_atac += b; all_gene += c
        write_summaries(all_cls, all_atac, all_gene)
        return

    class_rows, atac_rows, gene_rows = [], [], []
    for gkey in args.species:
        print(f"[10] {gkey}: merging", flush=True)
        tab = os.path.join(ROOT, "out", f"{gkey}_atac.tsv.gz")
        ann = os.path.join(ROOT, "in", "annotated", f"{gkey}_annotated.tsv.gz")
        seg = os.path.join(ROOT, "work", "segments", f"{gkey}.tsv")
        tmp = tab + ".tmp"

        cls_seg = {}
        cls_uniq = {}
        atac_cls = {}
        atac_tss = {}
        genes = {}
        seen = set()

        with open(seg, newline="") as fs, gzip.open(ann, "rt", newline="") as fa, \
                gzip.open(tab, "rt", newline="") as ft, \
                gzip.open(tmp, "wt", newline="") as fo:
            rs, ra, rt = csv.reader(fs, delimiter="\t"), csv.reader(fa, delimiter="\t"), \
                csv.reader(ft, delimiter="\t")
            hs = next(rs)
            ha = next(ra)
            ht = next(rt)
            si = {c: i for i, c in enumerate(hs)}
            ai = {c: i for i, c in enumerate(ha)}
            ti = {c: i for i, c in enumerate(ht)}

            w = csv.writer(fo, delimiter="\t", lineterminator="\n")
            w.writerow(HEADER)

            n = 0
            for sr, ar, tr in zip(rs, ra, rt):
                n += 1
                if n % 100000 == 0:
                    if (sr[si["engine"]] != ar[ai["engine"]]
                            or sr[si["parent_id"]] != ar[ai["parent_id"]]
                            or sr[si["segment_index"]] != ar[ai["segment_index"]]):
                        raise SystemExit(f"row {n}: segments/annotated key mismatch")
                a = ar[ai["Annotation"]]
                cls = anno_class(a)
                tss = ar[ai["Distance to TSS"]]
                gene = first_gene(ar[ai["Gene Name"]])
                rh = ar[ai["repeat_hit"]]
                ann_vals = [a, ar[ai["Detailed Annotation"]], tss,
                            ar[ai["Nearest PromoterID"]], ar[ai["Gene Name"]],
                            ar[ai["Gene Type"]], rh, ar[ai["anno_status"]]]
                uid = tr[ti["uid"]]
                open_state = tr[ti["atac_open_state"]]
                signal = tr[ti["atac_signal_mean"]]
                ndr = tr[ti["ndr_flag"]]

                is_ok = sr[si["status"]] == "ok"
                if is_ok and cls != "NA":
                    cls_seg[cls] = cls_seg.get(cls, 0) + 1
                if is_ok and uid not in seen:
                    seen.add(uid)
                    if cls != "NA":
                        cls_uniq[cls] = cls_uniq.get(cls, 0) + 1
                    if open_state in ("open", "closed"):
                        for key, dim in ((cls, "anno_class"), (tss_bin(tss), "tss_bin")):
                            if key == "NA":
                                continue
                            store = atac_cls if dim == "anno_class" else atac_tss
                            v = store.setdefault(key, [0, 0, 0.0, 0])
                            v[0] += 1
                            if open_state == "open":
                                v[1] += 1
                            try:
                                v[2] += float(signal)
                                v[3] += 1
                            except (TypeError, ValueError):
                                pass
                        if gene != "NA":
                            g = genes.setdefault(gene, [0, 0, 0.0, 0, 0])
                            g[0] += 1
                            if open_state == "open":
                                g[1] += 1
                            if ndr == "TRUE":
                                g[4] += 1
                            try:
                                g[2] += float(signal)
                                g[3] += 1
                            except (TypeError, ValueError):
                                pass

                out = [tr[ti[c]] for c in HEADER[:16]] + ann_vals + \
                      [tr[ti[c]] for c in HEADER[24:]]
                w.writerow(out)

        os.replace(tmp, tab)
        print(f"[10] {gkey}: {n} rows -> {tab}", flush=True)

        tot_s = sum(cls_seg.values())
        for k, v in sorted(cls_seg.items(), key=lambda x: -x[1]):
            class_rows.append([gkey, "segment", k, v, f"{v / tot_s:.4f}"])
        tot_u = sum(cls_uniq.values())
        for k, v in sorted(cls_uniq.items(), key=lambda x: -x[1]):
            class_rows.append([gkey, "unique", k, v, f"{v / tot_u:.4f}"])

        for dim, store in (("anno_class", atac_cls), ("tss_bin", atac_tss)):
            for k, v in sorted(store.items(), key=lambda x: -x[1][0]):
                n_, op, ssig, nsig = v
                atac_rows.append([gkey, dim, k, n_, f"{op / n_:.4f}",
                                  f"{(n_ - op) / n_:.4f}",
                                  f"{ssig / nsig:.4f}" if nsig else "NA"])

        for g, v in sorted(genes.items(), key=lambda x: -x[1][1])[:5000]:
            n_, op, ssig, nsig, nd = v
            gene_rows.append([gkey, g, n_, op, n_ - op,
                              f"{op / n_:.4f}" if n_ else "NA",
                              f"{ssig / nsig:.4f}" if nsig else "NA",
                              f"{nd / n_:.4f}" if n_ else "NA"])
        del seen

    write_summaries(class_rows, atac_rows, gene_rows)
    print("[10] done")


if __name__ == "__main__":
    main()
