#!/usr/bin/env python3
"""14_te_atac.py -- TE-class stratification of ecc loci and their ATAC openness.

Only species with a RepeatMasker GFF are processed (Arabidopsis, Solanum);
Triticum has no repeat GFF and the Oryza RepeatMasker run is still incomplete.

A locus is assigned the TE class (LTR/Gypsy, LINE/L1, DNA/MULE-MuDR, ...) with
the largest bp overlap against the repeat annotation. Intervals longer than
1 Mb (Flye multi-contig assemblies) are left unclassified: a single class is
not meaningful for them and they would explode the intersect.

Outputs:
  work/repeats/{gkey}.uid_te_class.tsv.gz   uid -> te_class, te_bp, te_frac
  out/te_class_atac.tsv                     openness per TE class
  out/te_overall_atac.tsv                   TE vs non-TE openness
"""
from __future__ import annotations

import csv
import gzip
import os
import re
import subprocess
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
GFF = {
    "Arabidopsis_thaliana": "/home/siyangming/PublicDB/reference/Arabidopsis_thaliana/"
                            "Arabidopsis_thaliana.repeatmasker.gff3.gz",
    "Solanum_lycopersicum": "/home/siyangming/PublicDB/reference/Solanum_lycopersicum/"
                            "Solanum_lycopersicum.repeatmasker.gff3.gz",
}
MAX_LEN = 1_000_000
NOTE_RE = re.compile(r"Note=([^;]+)")
csv.field_size_limit(sys.maxsize)


def sizes(gkey):
    path = os.path.join(ROOT, "config/chrom_sizes", f"{gkey}.sizes")
    with open(path) as fh:
        return {line.split("\t")[0] for line in fh if line.strip()}


def build_te_bed(gkey):
    """RepeatMasker GFF -> BED4 (chrom, start0, end, class), sorted."""
    bed = os.path.join(ROOT, "work/repeats", f"{gkey}.te.bed")
    if os.path.exists(bed) and os.path.getsize(bed) > 0:
        return bed
    tmp = bed + ".tmp"
    keep = sizes(gkey)
    with gzip.open(GFF[gkey], "rt") as fh, open(tmp, "w") as fo:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "repeat_region" or p[0] not in keep:
                continue
            m = NOTE_RE.search(p[8])
            cls = m.group(1) if m else "Unknown"
            fo.write(f"{p[0]}\t{int(p[3]) - 1}\t{p[4]}\t{cls}\n")
    subprocess.run(["bedtools", "sort", "-i", tmp,
                    "-g", os.path.join(ROOT, "config/chrom_sizes", f"{gkey}.sizes")],
                   stdout=open(bed, "w"), check=True)
    os.remove(tmp)
    return bed


def small_uid_bed(gkey):
    """Subset of ecc intervals short enough for a meaningful TE class."""
    src = os.path.join(ROOT, "in/ecc_beds", f"{gkey}.bed")
    out = os.path.join(ROOT, "work/repeats", f"{gkey}.uid_small.bed")
    keep = sizes(gkey)
    n = 0
    with open(src) as fi, open(out, "w") as fo:
        for line in fi:
            p = line.rstrip("\n").split("\t")
            if p[0] not in keep:
                continue
            if int(p[2]) - int(p[1]) > MAX_LEN:
                continue
            fo.write(line)
            n += 1
    return out, n


def assign_classes(gkey, bed, te_bed):
    """Dominant TE class per uid by bp overlap."""
    out = os.path.join(ROOT, "work/repeats", f"{gkey}.uid_te_class.tsv.gz")
    if os.path.exists(out) and os.path.getsize(out) > 0:
        print(f"[14] {gkey}: reuse {os.path.basename(out)}", flush=True)
        return out
    proc = subprocess.Popen(["bedtools", "intersect", "-a", bed, "-b", te_bed,
                             "-wa", "-wb"], stdout=subprocess.PIPE, text=True)
    best = {}
    nrows = 0
    for line in proc.stdout:
        p = line.rstrip("\n").split("\t")
        uid = p[3]
        cls = p[9]
        ov = min(int(p[2]), int(p[8])) - max(int(p[1]), int(p[7]))
        if ov <= 0:
            continue
        nrows += 1
        acc = best.setdefault(uid, {})
        acc[cls] = acc.get(cls, 0) + ov
    if proc.wait() != 0:
        raise SystemExit(f"bedtools intersect failed for {gkey}")
    with gzip.open(out, "wt") as fo:
        fo.write("uid\tte_class\tte_bp\tte_frac\n")
        for line in open(bed):
            p = line.rstrip("\n").split("\t")
            length = max(int(p[2]) - int(p[1]), 1)
            acc = best.get(p[3])
            if not acc:
                fo.write(f"{p[3]}\tNA\t0\t0\n")
            else:
                c, bp = max(acc.items(), key=lambda x: x[1])
                fo.write(f"{p[3]}\t{c}\t{bp}\t{bp / length:.4f}\n")
    print(f"[14] {gkey}: {len(best)} uids with TE class from {nrows} overlaps", flush=True)
    return out


def load_classes(path):
    d = {}
    with gzip.open(path, "rt") as fh:
        r = csv.reader(fh, delimiter="\t")
        next(r)
        for uid, cls, bp, frac in r:
            d[uid] = (cls, int(bp), float(frac))
    return d


def openness(gkey):
    """uid-level ATAC openness and ecc_class from the merged main table."""
    tab = os.path.join(ROOT, "out", f"{gkey}_atac.tsv.gz")
    keep = sizes(gkey)
    seen = set()
    rows = []
    with gzip.open(tab, "rt", newline="") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        for row in r:
            if row["chrom"] not in keep:
                continue
            uid = row["uid"]
            if uid in seen:
                continue
            seen.add(uid)
            try:
                sig = float(row["atac_signal_mean"])
            except (TypeError, ValueError):
                sig = None
            rows.append((uid, row["atac_open_state"], sig, row["ecc_class"]))
    return rows


def main():
    os.makedirs(os.path.join(ROOT, "work/repeats"), exist_ok=True)
    cls_rows, all_rows = [], []
    for gkey in ("Arabidopsis_thaliana", "Solanum_lycopersicum"):
        te_bed = build_te_bed(gkey)
        bed, n_small = small_uid_bed(gkey)
        cls_path = assign_classes(gkey, bed, te_bed)
        cls = load_classes(cls_path)
        rows = openness(gkey)

        store = {}
        overall = {}
        for uid, state, sig, ecc in rows:
            c = cls.get(uid)
            if c is None:
                continue  # >1 Mb / no reliable TE assignment: NA, excluded
            tcls = c[0]
            if tcls == "NA":
                tcls, grp = "nonTE", "nonTE"
            else:
                # rDNA arrays are hyper-accessible nucleolar loci; keep them
                # apart so they do not inflate the bulk TE group.
                grp = "TE_rRNA" if tcls == "rRNA" else "TE"
            if state not in ("open", "closed"):
                continue  # NA open state never enters the statistics
            for key in (tcls,):
                v = store.setdefault(key, [0, 0, 0.0, 0])
                v[0] += 1
                if state == "open":
                    v[1] += 1
                if sig is not None:
                    v[2] += sig; v[3] += 1
            v = overall.setdefault(grp, [0, 0, 0.0, 0])
            v[0] += 1
            if state == "open":
                v[1] += 1
            if sig is not None:
                v[2] += sig; v[3] += 1

        for k, v in sorted(store.items(), key=lambda x: -x[1][0]):
            n, op, ss, ns = v
            cls_rows.append([gkey, k, n, f"{op / n:.4f}", f"{(n - op) / n:.4f}",
                             f"{ss / ns:.4f}" if ns else "NA"])
        for k, v in overall.items():
            n, op, ss, ns = v
            all_rows.append([gkey, k, n, f"{op / n:.4f}", f"{(n - op) / n:.4f}",
                             f"{ss / ns:.4f}" if ns else "NA"])
        print(f"[14] {gkey}: {len(rows)} nuclear uids, {n_small} <= {MAX_LEN} bp", flush=True)

    with open(os.path.join(FIG, "te_class_atac.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["genome_key", "te_class", "n_loci", "open_frac", "closed_frac",
                    "mean_signal"])
        w.writerows(cls_rows)
    with open(os.path.join(FIG, "te_overall_atac.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["genome_key", "group", "n_loci", "open_frac", "closed_frac",
                    "mean_signal"])
        w.writerows(all_rows)
    print("[14] wrote out/te_class_atac.tsv and out/te_overall_atac.tsv", flush=True)


if __name__ == "__main__":
    main()
