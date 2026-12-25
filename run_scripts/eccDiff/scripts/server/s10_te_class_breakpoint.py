#!/usr/bin/env python3
# s10_te_class_breakpoint.py —— 按 ecc 位点的 TE 类别分组，计算断点 ±2 kb 多组学信号 + 统计检验
#
# 输入:
#   $STAGE/loci_breakpoints_cat.tsv        (locus_id, chrom, start, end, detail_cat)  —— 上游 s08 同款
#   $STAGE/background_random_regions.tsv   (region_id, chrom, start, end, size, size_stratum, group)
#   MSU7 repeat GFF3 (osa1_r7.asm.repeat_masked.gff3.gz) —— 42.5% 基因组；Note 关键词 -> TE 类别
#   beds: sirna_24nt_clusters.bed, dmr_HZ_{Y,R}_{CHH,CHG,CpG}.bed (col5==1)
#   ATAC bigWig: 8 samples
# 输出 ($OUT):
#   te_class_locus.tsv                   位点级 TE 分类表（含各类 bp、纯度）
#   te_class_background.tsv              20,000 背景窗口的同口径 TE 分类
#   breakpoint_profiles_multitrack_te.tsv   track,group,te_class,endpoint,bin,signal_median,signal_mean,n_loci
#   te_class_bp_center.tsv.gz            位点×断点 的中心(±100bp)信号（宽表）
#   te_class_center_summary.tsv          track,endpoint,te_class,n,median,mean,q25,q75
#   te_class_breakpoint_stats.tsv        (a) 中心(±100bp) vs 侧翼(0.5–2kb) 配对 Wilcoxon
#   te_class_between_stats.tsv           (b) Kruskal-Wallis + 两两 Mann-Whitney (BH FDR)
#   te_class_enrichment_vs_bg.tsv        (c) ecc vs 背景 的 TE 类别分布 Fisher + 总体卡方
import os, re, gzip, time, urllib.parse
import numpy as np, pandas as pd
import pyBigWig
from scipy import stats

STAGE = os.environ.get("STAGE", "/home/siyangming/PlanteccDNADB/eccDiff/work/_eccDiff_stage/enrich")
OUT = os.environ.get("OUT", "/home/siyangming/PlanteccDNADB/eccDiff/work/_eccDiff_stage/te_bp")
BEDS = "/home/siyangming/PlanteccDNADB/eccDiff/out/results/epigenome/beds"
GFF = "/home/siyangming/PublicDB/reference/Oryza_sativa/osa1_r7.asm.repeat_masked.gff3.gz"
ATAC_BW = "/data2/users/lvkaixia/Thesis_topic/Huazhan/Raw_data/ATAC/liu_atac/msu7"
FAI = "/home/siyangming/PublicDB/reference/Oryza_sativa/Oryza_sativa.IRGSP-1.0.dna.fa.gz.fai"
os.makedirs(OUT, exist_ok=True)

BINW, FLANK, NBINS = 100, 2000, 40          # ±2 kb, 100 bp × 40 bins
CENTER_SLICE = slice(19, 21)                 # ±100 bp 中心
FLANK_IDX = np.r_[0:15, 25:40]               # 0.5–2 kb 两侧（去掉中心 ±500 bp）
MIN_SIZE, MAX_SIZE = 50, 5000                # 位点 size 过滤：50–5,000 bp
TE_CLASSES = ["LTR_Gypsy", "LTR_Copia", "LTR_Other", "DNA_TIR", "Other_TE"]
TE_ALL = TE_CLASSES
ATAC_SAMPLES = [f"ATAC_{t}_{r}{i}" for t in ("ct", "dt4") for r in ("L", "R") for i in (1, 2)]
ATAC_GROUP = {s: f"{'Leaf' if '_L' in s else 'Root'}_{s.split('_')[1].upper()}" for s in ATAC_SAMPLES}
GROUPS = ["Leaf_CT", "Leaf_DT4", "Root_CT", "Root_DT4"]

T0 = time.time()
def log(*a):
    print("[s10 %6.1fs]" % (time.time() - T0), *a, flush=True)

def canon(c):
    m = re.search(r"(\d+)$", str(c).strip())
    if m:
        n = int(m.group(1))
        if 1 <= n <= 12:
            return "chr%d" % n
    return str(c).strip()

# ---- chromosome sizes -------------------------------------------------------
chrom_len = {}
with open(FAI) as fh:
    for ln in fh:
        p = ln.split("\t")
        c = canon(p[0])
        if c.startswith("chr") and c[3:].isdigit() and 1 <= int(c[3:]) <= 12:
            chrom_len[c] = int(p[1])
CHROMS = ["chr%d" % i for i in range(1, 13)]
assert len(chrom_len) == 12, chrom_len
log("chrom sizes:", chrom_len)

# ---- TE 类别定义（MSU7 repeat GFF3 的 Note 关键词） ---------------------------
def te_category(note, name):
    """MSU7 repeat_region Note -> TE 类别；返回 None 表示非 TE（简单重复/端粒/rRNA/unclassified）"""
    note = urllib.parse.unquote(note).lower()
    nm = name.lower()
    if "gypsy" in note:
        return "LTR_Gypsy"
    if "copia" in note:
        return "LTR_Copia"
    if "helitron" in note or "helitron" in nm:
        return "DNA_Helitron"
    if "sine" in note or re.search(r"\bline\b", note):
        return "Other_TE"
    if "retrotransposon" in note or "retrotransposon" in nm:
        if "ltr" in note or "centromere" in note:
            return "LTR_Other"
        return "Other_TE"
    if "mite" in note or "tourist" in note or "stowaway" in note:
        return "DNA_TIR"
    if "transposon" in note or "transposable element" in note:
        return "DNA_TIR"
    return None

log("parsing MSU7 repeat GFF3 ...")
cls_iv = {c: {k: [] for k in TE_CLASSES} for c in CHROMS}   # chrom -> class -> list[(s,e)]
n_non_te = 0
n_tot_rec = 0
cls_len = {k: 0 for k in TE_CLASSES}
nonte_cat = {}
with gzip.open(GFF, "rt") as fh:
    for ln in fh:
        if ln.startswith("#"):
            continue
        t = ln.rstrip("\n").split("\t")
        if len(t) < 9:
            continue
        c = canon(t[0])
        if c not in chrom_len:
            continue
        name, note = "", ""
        for kv in t[8].split(";"):
            if kv.startswith("Name="):
                name = kv[5:]
            elif kv.startswith("Note="):
                note = kv[5:]
        s = int(t[3]) - 1
        e = min(int(t[4]), chrom_len[c])
        if e <= s:
            continue
        n_tot_rec += 1
        cat = te_category(note, name)
        if cat is None:
            n_non_te += 1
            key = urllib.parse.unquote(note).lower() or ("simple:" + re.sub(r"[0-9]", "", name)[:12])
            nonte_cat[key] = nonte_cat.get(key, 0) + 1
            continue
        cls_iv[c][cat].append((s, e))
        cls_len[cat] += e - s
log("MSU7 repeat_region total:", n_tot_rec, "non-TE:", n_non_te)
log("TE interval bp (unmerged, by class):", {k: round(v / 1e6, 2) for k, v in cls_len.items()})

# 合并每类区间（write class bed，便于复查）
tsv_bed = os.path.join(OUT, "msu7_repeats_te_class.bed")
with open(tsv_bed, "w") as out:
    for c in CHROMS:
        for k in TE_CLASSES:
            arr = np.array(sorted(cls_iv[c][k]), dtype=np.int64) if cls_iv[c][k] else np.zeros((0, 2), dtype=np.int64)
            if len(arr):
                out.write(f"# {c} {k} n={len(arr)}\n")
            # 记录成普通 bed（按 chrom 排序）
            for s, e in arr:
                out.write(f"{c}\t{s}\t{e}\t{k}\n")

# ---- 位点表 & 背景 -----------------------------------------------------------
log("loading loci ...")
loci = pd.read_csv(os.path.join(STAGE, "loci_breakpoints_cat.tsv"), sep="\t",
                   dtype={"locus_id": str, "chrom": str})
loci["chrom_c"] = loci["chrom"].map(canon)
loci["size"] = loci["end"] - loci["start"]
loci_all_n = len(loci)
loci = loci[loci["chrom_c"].isin(CHROMS)]
loci = loci[(loci["size"] >= MIN_SIZE) & (loci["size"] <= MAX_SIZE)].reset_index(drop=True)
log("loci: all nuclear %d -> after size [%d,%d] %d" % (loci_all_n, MIN_SIZE, MAX_SIZE, len(loci)))

bg = pd.read_csv(os.path.join(STAGE, "background_random_regions.tsv"), sep="\t",
                 dtype={"region_id": str, "chrom": str})
bg["chrom_c"] = bg["chrom"].map(canon)
bg["size"] = bg["end"] - bg["start"]
bg = bg[(bg["chrom_c"].isin(CHROMS)) & (bg["size"] >= MIN_SIZE) & (bg["size"] <= MAX_SIZE)].reset_index(drop=True)
log("background windows:", len(bg))

# ---- 按 chrom 逐类算 bp 覆盖 -------------------------------------------------
def te_bp_matrix(reg):
    """返回 DataFrame[n_reg x len(TE_CLASSES)]，按碱基重叠 bp"""
    n = len(reg)
    M = np.zeros((n, len(TE_CLASSES)), dtype=np.float32)
    for c in CHROMS:
        idx = np.where(reg["chrom_c"].values == c)[0]
        if len(idx) == 0:
            continue
        L = chrom_len[c]
        rs = reg["start"].values[idx].astype(np.int64)
        re_ = reg["end"].values[idx].astype(np.int64)
        for j, k in enumerate(TE_CLASSES):
            items = cls_iv[c][k]
            if not items:
                continue
            # 用 int32 累差（区间数最多数万）
            diff = np.zeros(L + 1, dtype=np.int32)
            arr = np.asarray(items, dtype=np.int64)
            np.add.at(diff, arr[:, 0], 1)
            np.add.at(diff, arr[:, 1], -1)
            np.cumsum(diff, out=diff)
            mask = diff[:-1] > 0
            cs = np.empty(L + 1, dtype=np.int32)
            cs[0] = 0
            np.cumsum(mask, dtype=np.int32, out=cs[1:])
            M[idx, j] = (cs[re_] - cs[rs]).astype(np.float32)
            del diff, mask, cs
        log("te bp done", c, len(idx))
    return M

log("TE bp per locus ...")
M = te_bp_matrix(loci)
for j, k in enumerate(TE_CLASSES):
    loci["bp_" + k] = M[:, j]
loci["te_bp_total"] = M.sum(axis=1)
loci["te_frac"] = (loci["te_bp_total"] / loci["size"]).clip(0, 1)
top1 = M.max(axis=1)
tot = M.sum(axis=1)
cls_arr = np.array(TE_CLASSES, dtype=object)
loci["te_class"] = np.where(tot > 0, cls_arr[M.argmax(axis=1)], "No_TE")
# 第二大类 & mixed 标记
M2 = M.copy()
M2[np.arange(len(M2)), M.argmax(axis=1)] = -1
sec = M2.max(axis=1)
loci["te_class2"] = np.where(sec > 0, cls_arr[M2.argmax(axis=1)], "")
loci["te_purity"] = np.where(tot > 0, top1 / np.maximum(tot, 1), 0)
loci["mixed"] = (sec > 0) & (sec >= 0.5 * np.maximum(top1, 1))
log("te_class distribution (loci):", loci["te_class"].value_counts().to_dict())
log("mixed flag:", int(loci["mixed"].sum()))
loci_out = loci[["locus_id", "chrom", "start", "end", "size", "detail_cat", "te_class", "te_class2",
                 "mixed", "te_bp_total", "te_frac", "te_purity"] +
                ["bp_" + k for k in TE_CLASSES]].copy()
loci_out.to_csv(os.path.join(OUT, "te_class_locus.tsv"), sep="\t", index=False)

log("TE bp per background ...")
Mb = te_bp_matrix(bg)
for j, k in enumerate(TE_CLASSES):
    bg["bp_" + k] = Mb[:, j]
bg["te_bp_total"] = Mb.sum(axis=1)
bg["te_frac"] = (bg["te_bp_total"] / bg["size"]).clip(0, 1)
tb = Mb.sum(axis=1)
bg["te_class"] = np.where(tb > 0, cls_arr[Mb.argmax(axis=1)], "No_TE")
bg_out = bg[["region_id", "chrom", "start", "end", "size", "size_stratum", "te_class", "te_bp_total", "te_frac"]].copy()
bg_out.to_csv(os.path.join(OUT, "te_class_background.tsv"), sep="\t", index=False)
log("te_class distribution (bg):", bg["te_class"].value_counts().to_dict())

# ---- 信号 bins ---------------------------------------------------------------
def bed_bins(path, sig_col=None):
    """返回 dict chrom -> np.ndarray (nbins, float32)，每 100 bp 为 0–1 覆盖比例"""
    d = {c: np.zeros(int(np.ceil(chrom_len[c] / BINW)) + 1, dtype=np.float32) for c in CHROMS}
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        log("WARN missing bed:", path)
        return d
    for ln in open(path):
        t = ln.rstrip("\n").split("\t")
        if len(t) < 3:
            continue
        c = canon(t[0])
        if c not in d:
            continue
        if sig_col is not None:
            if len(t) <= sig_col:
                continue
            try:
                if float(t[sig_col]) != 1:
                    continue
            except ValueError:
                continue
        s, e = int(float(t[1])), int(float(t[2]))
        e = min(e, chrom_len[c])
        if e <= s:
            continue
        a = d[c]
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
    for c in CHROMS:
        np.clip(d[c], 0, 1, out=d[c])
    return d

tracks = {}   # name -> dict chrom -> bins array (already padded? no)
tracks["siRNA24nt"] = bed_bins(os.path.join(BEDS, "sirna_24nt_clusters.bed"))
for grp, tag in (("Leaf", "Y"), ("Root", "R")):
    for ctx in ("CHH", "CHG", "CpG"):
        tracks[f"DMR_{grp}_{ctx}"] = bed_bins(os.path.join(BEDS, f"dmr_HZ_{tag}_{ctx}.bed"), sig_col=5)
log("bed tracks loaded:", [k for k in tracks])

# TE track：所有 TE 类区间并集
te_union = {c: np.zeros(int(np.ceil(chrom_len[c] / BINW)) + 1, dtype=np.float32) for c in CHROMS}
for c in CHROMS:
    a = te_union[c]
    for k in TE_CLASSES:
        items = cls_iv[c][k]
        if not items:
            continue
        arr = np.asarray(items, dtype=np.int64)
        b0 = arr[:, 0] // BINW
        b1 = arr[:, 1] // BINW
        np.add.at(a, b0, 1.0)
        np.add.at(a, b1, -1.0)
    np.cumsum(a, out=a)
    np.clip(a, 0, 1, out=a)
tracks["TE"] = te_union
log("TE union bins done")

# ATAC bigWig -> 4 组
atac = {g: {c: np.zeros(int(np.ceil(chrom_len[c] / BINW)) + 1, dtype=np.float32) for c in CHROMS} for g in GROUPS}
for smp in ATAC_SAMPLES:
    bw = pyBigWig.open(os.path.join(ATAC_BW, f"{smp}_msu7.bw"))
    bwchroms = {k.lower(): k for k in bw.chroms()}
    g = ATAC_GROUP[smp]
    for c in CHROMS:
        bn = bwchroms.get(c)
        if bn is None:
            log("WARN bw no chrom", smp, c); continue
        L = min(chrom_len[c], bw.chroms(bn))
        nb = L // BINW
        v = np.asarray(bw.values(bn, 0, nb * BINW, numpy=True), dtype=np.float32)
        v = np.nan_to_num(v, copy=False)
        atac[g][c][:nb] += v.reshape(nb, BINW).mean(axis=1)
        del v
    bw.close()
    log("ATAC read done", smp)
for g in GROUPS:
    for c in CHROMS:
        atac[g][c] /= 2.0
for g in GROUPS:
    tracks[f"ATAC_{g}"] = atac[g]
del atac
log("all tracks ready:", list(tracks.keys()))

# ---- 窗口提取 / profile / 中心-侧翼 -----------------------------------------
loci["chrom_c"] = loci["chrom"].map(canon)
pos_start = loci["start"].values.astype(np.int64)
pos_end = loci["end"].values.astype(np.int64)
cls_codes, cls_names = pd.factorize(loci["te_class"], sort=False)
n_loci = len(loci)
nb_cls = len(cls_names)

prof_rows = []
summary_rows = []
stat_rows = []
center_store = {}

ar40 = np.arange(NBINS)
for tname, tdict in tracks.items():
    grp_val = tname.split("_", 1)[1] if tname.startswith("ATAC_") else "all"
    pad = 20
    arrs_p = {c: np.concatenate([np.zeros(pad, dtype=np.float32), tdict[c],
                                  np.zeros(pad + 2, dtype=np.float32)]) for c in CHROMS}
    for ei, (ep, pos) in enumerate((("start", pos_start), ("end", pos_end))):
        V = np.zeros((n_loci, NBINS), dtype=np.float32)
        for c in CHROMS:
            idx = np.where(loci["chrom_c"].values == c)[0]
            if len(idx) == 0:
                continue
            b0 = pos[idx] // BINW            # padded 起点：pos//100 - 20 + 20
            ii = b0[:, None] + ar40[None, :]
            V[idx] = arrs_p[c][ii]
        # profile by class
        for ci, cname in enumerate(cls_names):
            m = cls_codes == ci
            if not m.any():
                continue
            sub = V[m]
            med = np.median(sub, axis=0)
            mean = sub.mean(axis=0)
            for b in range(NBINS):
                prof_rows.append((tname, grp_val, cname, ep, b, float(med[b]), float(mean[b]), int(m.sum())))
        center = V[:, CENTER_SLICE].mean(axis=1)
        flank = V[:, FLANK_IDX].mean(axis=1)
        center_store[(tname, ep)] = center
        # summary per class
        for ci, cname in enumerate(cls_names):
            m = cls_codes == ci
            if m.sum() < 5:
                continue
            x = center[m]
            summary_rows.append((tname, ep, cname, int(m.sum()), float(np.median(x)),
                                 float(x.mean()), float(np.percentile(x, 25)),
                                 float(np.percentile(x, 75))))
            d = center[m] - flank[m]
            nz = d[d != 0]
            if len(nz) >= 10:
                try:
                    p = float(stats.wilcoxon(center[m], flank[m], zero_method="wilcox",
                                             alternative="two-sided", method="approx").pvalue)
                except Exception:
                    p = np.nan
            else:
                p = 1.0 if len(nz) == 0 else np.nan
            stat_rows.append((tname, ep, cname, int(m.sum()),
                              float(np.median(center[m])), float(np.median(flank[m])),
                              float(np.median(d)), float(d.mean()),
                              float((d > 0).mean()), float((d < 0).mean()), p))
        log("profile done:", tname, ep)
    del arrs_p

prof = pd.DataFrame(prof_rows, columns=["track", "group", "te_class", "endpoint", "bin",
                                        "signal_median", "signal_mean", "n_loci"])
prof.to_csv(os.path.join(OUT, "breakpoint_profiles_multitrack_te.tsv"), sep="\t", index=False)
log("profile rows:", len(prof))

cen = pd.DataFrame({"locus_id": loci["locus_id"].values, "te_class": loci["te_class"].values,
                    "mixed": loci["mixed"].values})
for (tn, ep), arr in center_store.items():
    cen[f"center__{tn}__{ep}"] = np.round(arr, 5)
cen.to_csv(os.path.join(OUT, "te_class_bp_center.tsv.gz"), sep="\t", index=False, compression="gzip")
log("center table:", cen.shape)

summ = pd.DataFrame(summary_rows, columns=["track", "endpoint", "te_class", "n",
                                           "median", "mean", "q25", "q75"])
summ.to_csv(os.path.join(OUT, "te_class_center_summary.tsv"), sep="\t", index=False)

st_a = pd.DataFrame(stat_rows, columns=["track", "endpoint", "te_class", "n",
                                        "median_center", "median_flank", "median_diff",
                                        "mean_diff", "frac_center_gt_flank",
                                        "frac_center_lt_flank", "p"])
# BH FDR 在每个 track×endpoint 家族内
def bh(p):
    p = np.asarray(p, dtype=float)
    n = len(p)
    q = np.full(n, np.nan)
    ok = np.isfinite(p)
    if ok.sum() == 0:
        return q
    pv = p[ok]
    o = np.argsort(pv)
    r = np.arange(1, len(pv) + 1)
    qv = np.minimum.accumulate((pv[o] * len(pv) / r)[::-1])[::-1]
    qq = np.empty_like(qv); qq[o] = np.minimum(qv, 1.0)
    q[ok] = qq
    return q
st_a["fdr"] = st_a.groupby(["track", "endpoint"])["p"].transform(lambda x: pd.Series(bh(x.values), index=x.index))
st_a = st_a.sort_values(["track", "endpoint", "te_class"]).reset_index(drop=True)
st_a.to_csv(os.path.join(OUT, "te_class_breakpoint_stats.tsv"), sep="\t", index=False)

# ---- (b) 类别间差异：Kruskal-Wallis + 两两 Wilcoxon --------------------------
kw_rows, pw_rows = [], []
classes_present = [c for c in cls_names if (loci["te_class"] == c).sum() >= 5]
for tname in tracks:
    for ep in ("start", "end"):
        center = center_store[(tname, ep)]
        groups = [center[loci["te_class"].values == c] for c in classes_present]
        try:
            H, pkw = stats.kruskal(*groups)
        except Exception:
            H, pkw = np.nan, np.nan
        kw_rows.append((tname, ep, len(groups), float(H), float(pkw),
                        ";".join(f"{c}:{int(len(g))}" for c, g in zip(classes_present, groups))))
        for i in range(len(classes_present)):
            for j in range(i + 1, len(classes_present)):
                a, b = groups[i], groups[j]
                try:
                    u, p = stats.mannwhitneyu(a, b, alternative="two-sided")
                except Exception:
                    u, p = np.nan, np.nan
                pw_rows.append((tname, ep, classes_present[i], classes_present[j],
                                int(len(a)), int(len(b)),
                                float(np.median(a)), float(np.median(b)),
                                float(np.median(a) - np.median(b)), float(u), float(p)))
kw = pd.DataFrame(kw_rows, columns=["track", "endpoint", "n_classes", "H", "p", "class_n"])
kw["fdr"] = pd.Series(bh(kw["p"].values)) if len(kw) else np.nan
kw.to_csv(os.path.join(OUT, "te_class_kruskal_stats.tsv"), sep="\t", index=False)
pw = pd.DataFrame(pw_rows, columns=["track", "endpoint", "class1", "class2", "n1", "n2",
                                    "median1", "median2", "median_diff", "U", "p"])
pw["fdr"] = pw.groupby(["track", "endpoint"])["p"].transform(lambda x: pd.Series(bh(x.values), index=x.index))
pw.to_csv(os.path.join(OUT, "te_class_pairwise_stats.tsv"), sep="\t", index=False)

# ---- (c) ecc vs 背景 TE 类别分布 --------------------------------------------
all_classes = TE_CLASSES + ["No_TE"]
ec = loci["te_class"].value_counts().reindex(all_classes).fillna(0).astype(int)
bc = bg["te_class"].value_counts().reindex(all_classes).fillna(0).astype(int)
tab = pd.DataFrame({"te_class": all_classes, "n_ecc": ec.values, "n_bg": bc.values})
tab["pct_ecc"] = 100 * tab["n_ecc"] / tab["n_ecc"].sum()
tab["pct_bg"] = 100 * tab["n_bg"] / tab["n_bg"].sum()
ct = np.vstack([ec.values, bc.values])
chi2, pchi, dof, _ = stats.chi2_contingency(ct)
tab["OR"] = np.nan; tab["OR_lo"] = np.nan; tab["OR_hi"] = np.nan; tab["p"] = np.nan
tot_e, tot_b = ec.sum(), bc.sum()
for i, c in enumerate(all_classes):
    a = int(ec.iloc[i]); b = int(bc.iloc[i])
    odds, p = stats.fisher_exact([[a, tot_e - a], [b, tot_b - b]])
    tab.loc[i, "OR"] = odds
    tab.loc[i, "p"] = p
    # Wald CI on log OR
    if a > 0 and b > 0 and (tot_e - a) > 0 and (tot_b - b) > 0:
        se = np.sqrt(1/a + 1/(tot_e - a) + 1/b + 1/(tot_b - b))
        tab.loc[i, "OR_lo"] = np.exp(np.log(odds) - 1.96 * se)
        tab.loc[i, "OR_hi"] = np.exp(np.log(odds) + 1.96 * se)
tab["fdr"] = bh(tab["p"].values)
tab["chi2_overall_all_classes"] = chi2
tab["p_overall_all_classes"] = pchi
tab.to_csv(os.path.join(OUT, "te_class_enrichment_vs_bg.tsv"), sep="\t", index=False)
log("enrichment chi2=%.2f p=%.3g dof=%d" % (chi2, pchi, dof))
log("DONE ->", OUT)
