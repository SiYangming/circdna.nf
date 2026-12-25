#!/usr/bin/env python3
# s10_parse_annotation.py —— 汇总 eccAnnotation 最新 HOMER 注释到唯一位点
import csv, gzip, re, sys
from collections import Counter, defaultdict

IN = "/home/siyangming/_archive/eccAnnotation_old_20261224/out/Oryza_sativa_annotated.tsv.gz"
OUT = "/home/siyangming/PlanteccDNADB/eccDiff/work/_eccDiff_stage/enrich/locus_annotation_new.tsv"

import pandas as pd
tg = pd.read_csv("/home/siyangming/PlanteccDNADB/eccDiff/work/_eccDiff_stage/enrich/region_table.tsv", sep="\t",
                 usecols=["chrom","start","end"])
targets = set(zip(tg.chrom.astype(str), tg.start.astype(int), tg.end.astype(int)))
print("target loci", len(targets), flush=True)
agg = {}
with gzip.open(IN, "rt") as fh:
    rd = csv.reader(fh, delimiter="\t")
    hdr = next(rd)
    ix = {h: i for i, h in enumerate(hdr)}
    for row in rd:
        try:
            key = (row[ix["chrom"]], int(row[ix["start"]]), int(row[ix["end"]]))
        except Exception:
            continue
        if key not in targets:
            continue
        a = agg.get(key)
        if a is None:
            a = agg[key] = {"genes": set(), "detail": Counter(), "tss": [], "rep": 0, "gtype": set(), "desc": ""}
        pid = row[ix["Nearest PromoterID"]].strip()
        gname = row[ix["Gene Name"]].strip()
        g = gname if re.fullmatch(r"Os\d{2}g\d{7}", gname) else re.sub(r"-\d+$", "", pid)
        if g and g != "NA":
            a["genes"].add(g)
        d = row[ix["Detailed Annotation"]].strip() or row[ix["Annotation"]].strip()
        if d:
            a["detail"][d] += 1
        try:
            a["tss"].append(abs(float(row[ix["Distance to TSS"]])))
        except Exception:
            pass
        if row[ix["repeat_hit"]].strip() in ("1", "true", "True"):
            a["rep"] = 1
        gt = row[ix["Gene Type"]].strip()
        if gt and gt != "NA":
            a["gtype"].add(gt)
        if not a["desc"]:
            a["desc"] = row[ix["Gene Description"]].strip()

with open(OUT, "w", newline="") as fh:
    w = csv.writer(fh, delimiter="\t")
    w.writerow(["chrom","start","end","n_rows","genes","n_genes","detail_main","detail_n","min_tss_dist","repeat_hit","gene_types","description"])
    for (c, s, e), a in sorted(agg.items(), key=lambda x: (x[0][0], x[0][1])):
        w.writerow([c, s, e, sum(a["detail"].values()),
                    ";".join(sorted(a["genes"])), len(a["genes"]),
                    a["detail"].most_common(1)[0][0] if a["detail"] else "NA",
                    len(a["detail"]), min(a["tss"]) if a["tss"] else "NA",
                    a["rep"], ";".join(sorted(a["gtype"])), a["desc"][:120]])
print("unique loci", len(agg))
print("annotated loci with gene", sum(1 for a in agg.values() if a["genes"]))
