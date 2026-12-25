#!/usr/bin/env python3
"""13_drought_annotation.py -- annotate rice drought ecc regions with genes/TSS.

Builds TSS / gene-body / promoter(-1kb) BEDs from the IRGSP GTF, intersects the
1,628 leaf + 1,628 root regions, and summarizes Induced vs Lost.
"""
from __future__ import annotations

import csv
import gzip
import os
import re
import subprocess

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
GTF = "/home/siyangming/PublicDB/reference/Oryza_sativa/Oryza_sativa.IRGSP-1.0.63.gtf.gz"
DIFF = "/home/siyangming/_archive/eccDiff_old_20261224/archive_D50/differential"
SIZES = os.path.join(ROOT, "config/chrom_sizes/Oryza_sativa.sizes")

GENE_RE = re.compile(r'gene_id "([^"]+)"')
NAME_RE = re.compile(r'gene_name "([^"]+)"')
BIOTYPE_RE = re.compile(r'gene_biotype "([^"]+)"')


def run(cmd, **kw):
    return subprocess.run(cmd, capture_output=True, text=True, check=True, **kw).stdout


def build_beds():
    tss = os.path.join(ROOT, "work/oryza_tss.bed")
    gene = os.path.join(ROOT, "work/oryza_gene.bed")
    with open(SIZES) as fh:
        keep = {line.split("\t")[0] for line in fh if line.strip()}
    with gzip.open(GTF, "rt") as fh, open(tss, "w") as ft, open(gene, "w") as fg:
        for line in fh:
            if line.startswith("#"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) < 9 or p[2] != "gene" or p[0] not in keep:
                continue
            chrom, start, end, strand, attrs = p[0], int(p[3]), int(p[4]), p[6], p[8]
            bio = BIOTYPE_RE.search(attrs)
            if bio and bio.group(1) != "protein_coding":
                continue
            gid = GENE_RE.search(attrs)
            gname = NAME_RE.search(attrs)
            gid = gid.group(1) if gid else "NA"
            gname = gname.group(1) if gname else gid
            s0 = start - 1
            pos = s0 if strand != "-" else end - 1
            name = f"{gname}|{gid}"
            ft.write(f"{chrom}\t{pos}\t{pos + 1}\t{name}\n")
            fg.write(f"{chrom}\t{s0}\t{end}\t{name}\n")
    promoter = os.path.join(ROOT, "work/oryza_promoter.bed")
    with open(promoter, "w") as fo:
        subprocess.run(["bedtools", "slop", "-i", tss, "-g", SIZES, "-b", "1000"],
                       stdout=fo, check=True)
    for f in (tss, promoter):
        subprocess.run(f"bedtools sort -i {f} -g {SIZES} > {f}.sorted && mv {f}.sorted {f}",
                       shell=True, check=True)
    return tss, gene, promoter


def main():
    tss, gene, promoter = build_beds()
    rows = []
    gene_rows = []
    for tissue, fn in (("Leaf", "CircleMap_Leaf_drought.tsv"),
                       ("Root", "CircleMap_Root_drought.tsv")):
        status = {}
        with open(os.path.join(DIFF, fn)) as fh:
            for r in csv.DictReader(fh, delimiter="\t"):
                status[r["region_id"]] = r["status"]
        bed = os.path.join(ROOT, "work", f"drought_{tissue}.bed")
        sbed = os.path.join(ROOT, "work", f"drought_{tissue}.sorted.bed")
        subprocess.run(f"bedtools sort -i {bed} -g {SIZES} > {sbed}", shell=True, check=True)
        prom = {}
        for line in run(["bedtools", "intersect", "-c", "-a", sbed, "-b", promoter]).splitlines():
            p = line.split("\t")
            prom[p[3]] = int(p[-1])
        genes = {}
        for line in run(["bedtools", "intersect", "-c", "-a", sbed, "-b", gene]).splitlines():
            p = line.split("\t")
            genes[p[3]] = int(p[-1])
        nearest = {}
        for line in run(["bedtools", "closest", "-a", sbed, "-b", tss, "-d"]).splitlines():
            p = line.split("\t")
            nearest[p[3]] = (p[7], int(p[8])) if len(p) >= 9 else ("NA", -1)
        for line in run(["bedtools", "intersect", "-wa", "-wb", "-a", sbed, "-b", gene]).splitlines():
            p = line.split("\t")
            gene_rows.append((tissue, p[3], status.get(p[3], "NA"), p[7]))
        for line in open(sbed):
            p = line.rstrip("\n").split("\t")
            rid = p[3]
            rows.append({
                "tissue": tissue, "region_id": rid, "status": status.get(rid, "NA"),
                "length": int(p[2]) - int(p[1]),
                "promoter_n": prom.get(rid, 0), "gene_n": genes.get(rid, 0),
                "nearest_gene": nearest.get(rid, ("NA", -1))[0],
                "nearest_dist": nearest.get(rid, ("NA", -1))[1],
            })
    with open(os.path.join(FIG, "drought_region_annotation.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)

    import statistics
    from scipy.stats import mannwhitneyu
    summ = []
    tests = []
    for tissue in ("Leaf", "Root"):
        for st in ("Induced", "Lost", "Absent", "Shared"):
            g = [r for r in rows if r["tissue"] == tissue and r["status"] == st]
            if not g:
                continue
            summ.append({
                "tissue": tissue, "status": st, "n": len(g),
                "median_len_mb": round(statistics.median([r["length"] for r in g]) / 1e6, 3),
                "frac_promoter": round(sum(r["promoter_n"] > 0 for r in g) / len(g), 4),
                "frac_gene": round(sum(r["gene_n"] > 0 for r in g) / len(g), 4),
                "median_promoter_per_mb": round(statistics.median(
                    [r["promoter_n"] / max(r["length"], 1) * 1e6 for r in g]), 3),
                "median_gene_per_mb": round(statistics.median(
                    [r["gene_n"] / max(r["length"], 1) * 1e6 for r in g]), 3),
                "median_nearest_dist": statistics.median([r["nearest_dist"] for r in g]),
            })
        ind = [r for r in rows if r["tissue"] == tissue and r["status"] == "Induced"]
        los = [r for r in rows if r["tissue"] == tissue and r["status"] == "Lost"]
        if ind and los:
            for key in ("length", "promoter_per_mb", "gene_per_mb"):
                if key == "length":
                    a = [r["length"] for r in ind]
                    b = [r["length"] for r in los]
                else:
                    col = "promoter_n" if key == "promoter_per_mb" else "gene_n"
                    a = [r[col] / max(r["length"], 1) * 1e6 for r in ind]
                    b = [r[col] / max(r["length"], 1) * 1e6 for r in los]
                p = mannwhitneyu(a, b, alternative="two-sided").pvalue
                tests.append([tissue, key, len(a), len(b),
                              round(statistics.median(a), 3),
                              round(statistics.median(b), 3), f"{p:.4g}"])
                print(f"[13] {tissue} {key}: induced median {statistics.median(a):.2f} "
                      f"vs lost {statistics.median(b):.2f}, p={p:.3f}")
    with open(os.path.join(FIG, "drought_annotation_summary.tsv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, delimiter="\t", fieldnames=list(summ[0]))
        w.writeheader(); w.writerows(summ)
    with open(os.path.join(FIG, "drought_annotation_tests.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["tissue", "metric", "n_induced", "n_lost",
                    "median_induced", "median_lost", "mannwhitney_p"])
        w.writerows(tests)

    seen = set()
    with gzip.open(os.path.join(FIG, "drought_region_genes.tsv.gz"), "wt") as fh:
        fh.write("tissue\tregion_id\tstatus\tgene\n")
        for t, rid, st, g in gene_rows:
            key = (t, rid, g)
            if key in seen:
                continue
            seen.add(key)
            fh.write(f"{t}\t{rid}\t{st}\t{g}\n")

    from scipy.stats import mannwhitneyu
    fams = [("LEA", "LEA"), ("PP2C", "PP2C"), ("ERF/AP2", "ERF|AP2"),
            ("bZIP", "bZIP"), ("WRKY", "WRKY"), ("DREB/CBF", "DREB|CBF"),
            ("NCED", "NCED"), ("HSP", "HSP")]
    by_region = {}
    for t, rid, st, g in gene_rows:
        by_region.setdefault((t, rid, st), set()).add(g)
    length = {(r["tissue"], r["region_id"]): r["length"] for r in rows}
    fam_rows = []
    for tissue in ("Leaf", "Root"):
        for name, pat in fams:
            vals = {"Induced": [], "Lost": []}
            for (t, rid, s), gs in by_region.items():
                if t != tissue or s not in vals:
                    continue
                n = sum(1 for g in gs if re.search(pat, g.split("|", 1)[0]))
                vals[s].append(n / max(length[(t, rid)], 1) * 1e6)
            # regions without any gene body still count as zero density
            for s in vals:
                n_all = len([r for r in rows if r["tissue"] == tissue and r["status"] == s])
                vals[s] += [0.0] * (n_all - len(vals[s]))
            if not vals["Induced"] or not vals["Lost"]:
                continue
            p = mannwhitneyu(vals["Induced"], vals["Lost"], alternative="two-sided").pvalue
            fam_rows.append([tissue, name,
                             round(statistics.median(vals["Induced"]), 3),
                             round(statistics.median(vals["Lost"]), 3),
                             round(statistics.mean(vals["Induced"]), 3),
                             round(statistics.mean(vals["Lost"]), 3),
                             f"{p:.4g}"])
    with open(os.path.join(FIG, "drought_gene_family.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["tissue", "family", "median_induced_per_mb", "median_lost_per_mb",
                    "mean_induced_per_mb", "mean_lost_per_mb", "mannwhitney_p"])
        w.writerows(fam_rows)

    print("wrote out/drought_region_annotation.tsv, drought_annotation_summary.tsv, "
          "drought_annotation_tests.tsv, drought_region_genes.tsv.gz, drought_gene_family.tsv")


if __name__ == "__main__":
    main()
