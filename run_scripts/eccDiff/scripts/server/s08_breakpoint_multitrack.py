#!/usr/bin/env python3
# s11_breakpoint_multitrack.py —— ecc 断点 ±2 kb 多组学信号（100 bp bins，40 bins）
# 输入: $IN/loci_breakpoints_cat.tsv (locus_id, chrom, start, end, detail_cat)
# 输出: $OUT/breakpoint_profiles_multitrack.tsv
#       track, group, cat, endpoint, bin, sum_signal, n_loci
import os, re
import numpy as np, pandas as pd, pyBigWig

IN = os.environ.get("IN", "/home/siyangming/PlanteccDNADB/eccDiff/work/_eccDiff_stage/enrich")
OUT = os.environ.get("OUT", IN)
BEDS = "/home/siyangming/PlanteccDNADB/eccDiff/out/results/epigenome/beds"
ATAC_BW = "/data2/users/lvkaixia/Thesis_topic/Huazhan/Raw_data/ATAC/liu_atac/msu7"
FAI = "/home/siyangming/PublicDB/reference/Oryza_sativa/Oryza_sativa.IRGSP-1.0.dna.fa.gz.fai"
RM = "/home/siyangming/PlanteccDNADB/eccDiff/in/annotation/Oryza_sativa.IRGSP-1.0.rm.out"

FLANK, BINW, BINS = 2000, 100, 40
MAX_PER_CAT = 6000
ATAC_SAMPLES = [f"ATAC_{t}_{r}{i}" for t in ("ct", "dt4") for r in ("L", "R") for i in (1, 2)]
ATAC_GROUP = {s: f"{'Leaf' if '_L' in s else 'Root'}_{s.split('_')[1].upper()}" for s in ATAC_SAMPLES}

def canon(c):
    c = str(c)
    return c if c.startswith("chr") else "chr" + c

sizes = {}
with open(FAI) as fh:
    for ln in fh:
        p = ln.split("\t")
        sizes[canon(p[0])] = int(p[1])

loci = pd.read_csv(os.path.join(IN, "loci_breakpoints_cat.tsv"), sep="\t")
loci["chrom"] = loci.chrom.map(canon)
parts = []
for cat, sub in loci.groupby("detail_cat"):
    parts.append(sub.sample(MAX_PER_CAT, random_state=11) if len(sub) > MAX_PER_CAT else sub)
loci = pd.concat(parts)
print("loci used:", len(loci), loci.detail_cat.value_counts().to_dict(), flush=True)

def bin_cover(bed_paths):
    arr = {c: np.zeros(L // BINW + 2, dtype=np.float32) for c, L in sizes.items()}
    for bp in bed_paths:
        if not os.path.exists(bp) or os.path.getsize(bp) == 0:
            continue
        for ln in open(bp):
            t = ln.rstrip("\n").split("\t")
            if len(t) < 3:
                continue
            c = canon(t[0])
            if c not in arr:
                continue
            s, e = int(t[1]), int(t[2])
            if e <= s:
                continue
            a = arr[c]
            n = len(a)
            b0, b1 = s // BINW, e // BINW
            if b1 >= n:
                b1, e = n - 1, min(e, n * BINW)
            if b0 == b1:
                a[b0] += (e - s) / BINW
            else:
                a[b0] += ((b0 + 1) * BINW - s) / BINW
                if b1 > b0 + 1:
                    a[b0 + 1:b1] += 1.0
                a[b1] += (e - b1 * BINW) / BINW
    return arr

rows = []
def push(track, group, cat, ep, mat):
    if mat is None or len(mat) == 0:
        return
    med = np.nanmedian(mat, axis=0)
    mean = np.nanmean(mat, axis=0)
    for i in range(BINS):
        rows.append((track, group, cat, ep, i, float(med[i]), float(mean[i]), len(mat)))

def agg_bed(track, group, arr):
    for cat, sub in loci.groupby("detail_cat"):
        for ep in ("start", "end"):
            vals = []
            for pos, chrom in zip(sub[ep].values, sub.chrom.values):
                a = arr.get(chrom)
                if a is None:
                    continue
                b0 = int(pos - FLANK) // BINW
                if b0 < 0 or b0 + BINS > len(a):
                    continue
                vals.append(a[b0:b0 + BINS])
            push(track, group, cat, ep, np.vstack(vals) if vals else None)
    print("done", track, group, flush=True)

# ---------- bed 类信号 ----------
sirna = [os.path.join(BEDS, "sirna_24nt_clusters.bed")]
agg_bed("siRNA24nt", "all", bin_cover(sirna))

for ctx in ("CHH", "CHG", "CpG"):
    for grp, tag in (("Leaf", "Y"), ("Root", "R")):
        beds = [os.path.join(BEDS, f"dmr_HZ_{tag}_{ctx}.bed")]
        agg_bed(f"DMR_{ctx}", grp, bin_cover(beds))

te_bed = os.path.join(IN, "te.bed")
if not os.path.exists(te_bed):
    sf = {"LTR": "LTR"}
    with open(te_bed, "w") as out:
        i = 0
        for ln in open(RM):
            i += 1
            if i <= 3:
                continue
            t = ln.split()
            if len(t) < 11:
                continue
            m = re.fullmatch(r"(?:chr|Chr)?0?(\d{1,2})", t[4])
            if not m or not (1 <= int(m.group(1)) <= 12):
                continue
            out.write(f"chr{int(m.group(1))}\t{int(t[5])-1}\t{int(t[6])}\n")
agg_bed("TE", "all", bin_cover([te_bed]))

# ---------- ATAC bigWig（逐碱基读取后按 100 bp 分箱，再按断点取窗） ----------
acc = {}
for smp in ATAC_SAMPLES:
    bw = pyBigWig.open(os.path.join(ATAC_BW, f"{smp}_msu7.bw"))
    arrs = {}
    for c in bw.chroms():
        L = bw.chroms(c)
        nb = int(L // BINW)
        v = np.asarray(bw.values(c, 0, nb * BINW, numpy=True), dtype=np.float32)
        arrs[c.lower()] = np.nan_to_num(v.reshape(nb, BINW).mean(axis=1))
    g = ATAC_GROUP[smp]
    for cat, sub in loci.groupby("detail_cat"):
        for ep in ("start", "end"):
            key = (g, cat, ep)
            mat = acc.get(key, [])
            for pos, chrom in zip(sub[ep].values, sub.chrom.values):
                a = arrs.get(str(chrom).lower())
                if a is None:
                    continue
                b0 = int(pos) // BINW - FLANK // BINW
                if b0 < 0 or b0 + BINS > len(a):
                    continue
                mat.append(a[b0:b0 + BINS])
            acc[key] = mat
    bw.close()
    del arrs
    print("atac done", smp, flush=True)

for (g, cat, ep), mat in acc.items():
    push(f"ATAC_{g.split('_')[0]}", g, cat, ep, np.vstack(mat) if mat else None)

df = pd.DataFrame(rows, columns=["track", "group", "cat", "endpoint", "bin",
                                 "signal_median", "signal_mean", "n_loci"])
df.to_csv(os.path.join(OUT, "breakpoint_profiles_multitrack.tsv"), sep="\t", index=False)
print("rows", len(df))
print(df.groupby(["track", "group"]).size())
