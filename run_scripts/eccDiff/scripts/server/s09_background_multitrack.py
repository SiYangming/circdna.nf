#!/usr/bin/env python3
# s09_background_multitrack.py —— 在 lab65 为 ecc 位点 + 无 ecc 背景窗口计算多组学区域信号
# 输入 : $STAGE/ecc_bg_regions.tsv (region_id, chrom, start, end, size, group)
# 输出 : $STAGE/ecc_bg_multitrack_signals.tsv
#   区域级指标：
#     ATAC_<group>          : 8 个 bigWig 按 Leaf/Root × CT/DT4 两组重复的区域内平均信号 (mean of 2 reps)
#     ATAC_<group>_cov      : 区域内信号 > 0 的碱基比例
#     cov_sirna, n_sirna    : 24nt cluster bed 覆盖比例 / 重叠 cluster 数
#     cov_DMR_HZ_{Y,R}_{CHH,CHG,CpG} : 华占叶(Y)/根(R) 显著 DMR (q<0.05 & |diff|>=0.1, sig=1) 覆盖比例
#     cov_TE                : te.bed (RepeatMasker 并集) 覆盖比例
#     cov_RdDM              : 24nt cluster ∩ (HZ 叶/根 CHH 显著 DMR 并集) 覆盖比例
#     cov_OCR_{ct_L,dt4_L,ct_R,dt4_R,any} : OCR union bed 覆盖比例
#     n_*                   : 与各个 bed 有 bp 重叠的区间数目（用于 A2 是否有差异 DMR/ATAC）
#     annot_class           : 中点落入 exon/intron/utr/promoter 的注释（背景分层用；Exon/Intron/Other/Intergenic）
import os, sys, re, time
import numpy as np, pandas as pd, pyBigWig

STAGE = os.environ.get("STAGE", "/home/siyangming/PlanteccDNADB/eccDiff/work/_eccDiff_stage/enrich")
BEDS = "/home/siyangming/PlanteccDNADB/eccDiff/out/results/epigenome/beds"
ANNOT = "/home/siyangming/PlanteccDNADB/eccDiff/out/results/annotation/annot_beds"
ATAC_BW = "/data2/users/lvkaixia/Thesis_topic/Huazhan/Raw_data/ATAC/liu_atac/msu7"
FAI = "/home/siyangming/PublicDB/reference/Oryza_sativa/Oryza_sativa.IRGSP-1.0.dna.fa.gz.fai"
IN = os.path.join(STAGE, "ecc_bg_regions.tsv")
OUT = os.path.join(STAGE, "ecc_bg_multitrack_signals.tsv")
TEST_CHROM = os.environ.get("TEST_CHROM", "").strip()

T0 = time.time()
def log(*a):
    print("[s09 %6.1fs]" % (time.time() - T0), *a, flush=True)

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

# ---- regions ----------------------------------------------------------------
reg = pd.read_csv(IN, sep="\t", dtype={"region_id": str, "chrom": str})
reg["chrom_c"] = reg["chrom"].map(canon)
reg = reg[reg["chrom_c"].isin(CHROMS)].reset_index(drop=True)
if TEST_CHROM:
    reg = reg[reg["chrom_c"] == canon(TEST_CHROM)].reset_index(drop=True)
    OUT = os.environ.get("OUT", "/tmp/test_signals.tsv")
n = len(reg)
log("regions:", n, reg["group"].value_counts().to_dict())
rs = reg["start"].values.astype(np.int64)
re_ = reg["end"].values.astype(np.int64)
rlen = (re_ - rs).astype(np.float64)
mid = ((rs + re_) // 2)
idx_by_chrom = {c: np.where(reg["chrom_c"].values == c)[0] for c in CHROMS}
for c in CHROMS:
    if len(idx_by_chrom[c]):
        assert np.all(rs[idx_by_chrom[c]] >= 0) and np.all(re_[idx_by_chrom[c]] <= chrom_len[c])
log("regions per chrom:", {c: len(idx_by_chrom[c]) for c in CHROMS if len(idx_by_chrom[c])})

# ---- bed loading helpers ----------------------------------------------------
def load_bed(path, sig_col=None):
    """dict chrom -> list of (start,end); sig_col: 0-based column that must equal 1"""
    d = {}
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        log("WARN missing bed:", path)
        return d
    with open(path) as fh:
        for ln in fh:
            t = ln.rstrip("\n").split("\t")
            if len(t) < 3:
                continue
            c = canon(t[0])
            if c not in chrom_len:
                continue
            if sig_col is not None:
                if len(t) <= sig_col:
                    continue
                try:
                    if float(t[sig_col]) != 1:
                        continue
                except ValueError:
                    continue
            try:
                s = int(float(t[1])); e = int(float(t[2]))
            except ValueError:
                continue
            if e <= s:
                continue
            s = max(0, s); e = min(e, chrom_len[c])
            if e > s:
                d.setdefault(c, []).append((s, e))
    return d

def merge_iv(items):
    if not items:
        return np.zeros((0, 2), dtype=np.int64)
    arr = np.array(items, dtype=np.int64)
    order = np.lexsort((arr[:, 1], arr[:, 0]))
    a = arr[order]
    out = []
    cs, ce = int(a[0, 0]), int(a[0, 1])
    for i in range(1, len(a)):
        s, e = int(a[i, 0]), int(a[i, 1])
        if s <= ce:
            if e > ce:
                ce = e
        else:
            out.append((cs, ce)); cs, ce = s, e
    out.append((cs, ce))
    return np.array(out, dtype=np.int64)

def merge_dict(iv_dict):
    return {c: merge_iv(v) for c, v in iv_dict.items()}

def count_overlaps(iv_dict, name=""):
    """per region number of overlapping intervals (exact count, any bp overlap)"""
    out = np.zeros(n, dtype=np.int32)
    for c in CHROMS:
        idx = idx_by_chrom[c]
        if len(idx) == 0:
            continue
        items = iv_dict.get(c)
        if items is None:
            continue
        arr = items if isinstance(items, np.ndarray) else np.array(items, dtype=np.int64)
        if len(arr) == 0:
            continue
        arr = np.asarray(arr, dtype=np.int64)
        st = np.sort(arr[:, 0])
        en = np.sort(arr[:, 1])
        s = rs[idx]; e = re_[idx]
        out[idx] = np.searchsorted(st, e, side="left") - np.searchsorted(en, s, side="right")
    return out

def coverage(iv_dict, name="", desc=""):
    """per region fraction of bases covered by >=1 interval"""
    out = np.zeros(n, dtype=np.float32)
    for c in CHROMS:
        idx = idx_by_chrom[c]
        if len(idx) == 0:
            continue
        L = chrom_len[c]
        items = iv_dict.get(c)
        if not items:
            continue
        diff = np.zeros(L + 1, dtype=np.int32)
        for s, e in items:
            diff[s] += 1
            diff[e] -= 1
        np.cumsum(diff, out=diff)
        mask = diff[:-1] > 0
        cs = np.empty(L + 1, dtype=np.int32)
        cs[0] = 0
        np.cumsum(mask, dtype=np.int32, out=cs[1:])
        s = rs[idx]; e = re_[idx]
        out[idx] = (cs[e] - cs[s]).astype(np.float32) / (e - s)
        del diff, mask, cs
    log("coverage done:", name, "mean=%.5f" % float(out.mean()), desc)
    return out

def intersection_coverage(iv1, iv2, name=""):
    out = np.zeros(n, dtype=np.float32)
    for c in CHROMS:
        idx = idx_by_chrom[c]
        if len(idx) == 0:
            continue
        L = chrom_len[c]
        a1 = iv1.get(c); a2 = iv2.get(c)
        if not a1 or not a2:
            continue

        def cnt(items):
            diff = np.zeros(L + 1, dtype=np.int32)
            for s, e in items:
                diff[s] += 1; diff[e] -= 1
            np.cumsum(diff, out=diff)
            return diff[:-1] > 0

        m = cnt(a1) & cnt(a2)
        cs = np.empty(L + 1, dtype=np.int32)
        cs[0] = 0
        np.cumsum(m, dtype=np.int32, out=cs[1:])
        s = rs[idx]; e = re_[idx]
        out[idx] = (cs[e] - cs[s]).astype(np.float32) / (e - s)
        del m, cs
    log("intersection coverage done:", name, "mean=%.5f" % float(out.mean()))
    return out

def merged_starts_ends(md):
    return {c: (arr[:, 0], arr[:, 1]) for c, arr in md.items() if len(arr)}

# ---- annotation class for background stratification -------------------------
annot_merged = {}
for nm in ["exon", "intron", "utr", "promoter"]:
    annot_merged[nm] = merge_dict(load_bed(os.path.join(ANNOT, nm + ".bed")))
annot_class = np.full(n, "Intergenic", dtype=object)
for nm, val in [("promoter", "Other"), ("utr", "Other"), ("intron", "Intron"), ("exon", "Exon")]:
    md = annot_merged[nm]
    for c in CHROMS:
        idx = idx_by_chrom[c]
        if len(idx) == 0 or c not in md:
            continue
        arr = md[c]; st = arr[:, 0]; en = arr[:, 1]
        mm = mid[idx]
        pos = np.searchsorted(st, mm, side="right") - 1
        valid = pos >= 0
        inside = np.zeros(len(idx), dtype=bool)
        inside[valid] = en[pos[valid]] > mm[valid]
        annot_class[idx[inside]] = val
log("annot_class:", pd.Series(annot_class).value_counts().to_dict())

# ---- ATAC bigWig ------------------------------------------------------------
ATAC_SAMPLES = [f"ATAC_{t}_{r}{i}" for t in ("ct", "dt4") for r in ("L", "R") for i in (1, 2)]
ATAC_GROUP = {s: ("Leaf_" if "_L" in s else "Root_") + s.split("_")[1].upper() for s in ATAC_SAMPLES}
GROUPS = ["Leaf_CT", "Leaf_DT4", "Root_CT", "Root_DT4"]
grp_mean = {g: [] for g in GROUPS}
grp_cov = {g: [] for g in GROUPS}
for smp in ATAC_SAMPLES:
    bw_path = os.path.join(ATAC_BW, f"{smp}_msu7.bw")
    bw = pyBigWig.open(bw_path)
    bwchroms = {k.lower(): k for k in bw.chroms()}
    smean = np.zeros(n, dtype=np.float32)
    scov = np.zeros(n, dtype=np.float32)
    for c in CHROMS:
        idx = idx_by_chrom[c]
        if len(idx) == 0:
            continue
        bn = bwchroms.get(c)
        if bn is None:
            log("WARN bw no chrom", smp, c); continue
        L = min(chrom_len[c], bw.chroms(bn))
        v = bw.values(bn, 0, L, numpy=True)
        v = np.nan_to_num(np.asarray(v, dtype=np.float32), copy=False)
        cs = np.cumsum(v, dtype=np.float64)
        nz = v > 0
        cs2 = np.empty(L + 1, dtype=np.int32); cs2[0] = 0
        np.cumsum(nz, dtype=np.int32, out=cs2[1:])
        s = rs[idx]; e = re_[idx]
        smean[idx] = ((cs[e] - cs[s]) / (e - s)).astype(np.float32)
        scov[idx] = ((cs2[e] - cs2[s]) / (e - s)).astype(np.float32)
        del v, cs, nz, cs2
    bw.close()
    g = ATAC_GROUP[smp]
    grp_mean[g].append(smean); grp_cov[g].append(scov)
    log("ATAC done:", smp, smp, "group", g, "mean mean=%.3f" % float(smean.mean()))

out_cols = {}
for g in GROUPS:
    out_cols[f"ATAC_{g}"] = np.mean(np.vstack(grp_mean[g]), axis=0).astype(np.float32)
    out_cols[f"ATAC_{g}_cov"] = np.mean(np.vstack(grp_cov[g]), axis=0).astype(np.float32)
del grp_mean, grp_cov

# ---- bed coverage features --------------------------------------------------
sirna = load_bed(os.path.join(BEDS, "sirna_24nt_clusters.bed"))
te = load_bed(os.path.join(ANNOT, "msu7_repeats.bed"))
ocr_beds = {}
for g, tag in [("ct_L", "ocr_ct_L"), ("dt4_L", "ocr_dt4_L"), ("ct_R", "ocr_ct_R"), ("dt4_R", "ocr_dt4_R")]:
    ocr_beds[g] = load_bed(os.path.join(BEDS, tag + ".bed"))
dmr_beds = {}
for tis, tag in [("Leaf", "Y"), ("Root", "R")]:
    for ctx in ["CHH", "CHG", "CpG"]:
        dmr_beds[(tis, ctx)] = load_bed(os.path.join(BEDS, f"dmr_HZ_{tag}_{ctx}.bed"), sig_col=5)

out_cols["cov_sirna"] = coverage(sirna, "sirna_24nt_clusters")
out_cols["n_sirna"] = count_overlaps(sirna, "sirna")
out_cols["cov_TE"] = coverage(te, "te.bed")
for (tis, ctx), iv in dmr_beds.items():
    out_cols[f"cov_DMR_HZ_{ 'Y' if tis=='Leaf' else 'R' }_{ctx}"] = coverage(iv, f"DMR_HZ_{tis}_{ctx}")
for g in ["ct_L", "dt4_L", "ct_R", "dt4_R"]:
    out_cols[f"cov_OCR_{g}"] = coverage(ocr_beds[g], f"OCR_{g}")
ocr_all = {}
for g in ocr_beds:
    for c, items in ocr_beds[g].items():
        ocr_all.setdefault(c, []).extend(items)
out_cols["cov_OCR_any"] = coverage(ocr_all, "OCR_any")

# RdDM: 24nt cluster ∩ (HZ leaf/root CHH sig DMR union)
chh_union = {}
for tis in ["Leaf", "Root"]:
    for c, items in dmr_beds[(tis, "CHH")].items():
        chh_union.setdefault(c, []).extend(items)
out_cols["cov_RdDM"] = intersection_coverage(sirna, chh_union, "siRNA x CHH_DMR")

# ---- bed overlap counts (for A2) --------------------------------------------
count_specs = [
    ("n_dmr_HZ_Y_CHH", os.path.join(BEDS, "dmr_HZ_Y_CHH.bed"), dmr_beds[("Leaf", "CHH")]),
    ("n_dmr_HZ_Y_CHG", os.path.join(BEDS, "dmr_HZ_Y_CHG.bed"), dmr_beds[("Leaf", "CHG")]),
    ("n_dmr_HZ_Y_CpG", os.path.join(BEDS, "dmr_HZ_Y_CpG.bed"), dmr_beds[("Leaf", "CpG")]),
    ("n_dmr_HZ_R_CHH", os.path.join(BEDS, "dmr_HZ_R_CHH.bed"), dmr_beds[("Root", "CHH")]),
    ("n_dmr_HZ_R_CHG", os.path.join(BEDS, "dmr_HZ_R_CHG.bed"), dmr_beds[("Root", "CHG")]),
    ("n_dmr_HZ_R_CpG", os.path.join(BEDS, "dmr_HZ_R_CpG.bed"), dmr_beds[("Root", "CpG")]),
]
for nm, path, iv in count_specs:
    out_cols[nm] = count_overlaps(iv, nm)
for nm in ["ocr_ct_L", "ocr_dt4_L", "ocr_ct_R", "ocr_dt4_R",
           "ocr_gain_L", "ocr_loss_L", "ocr_gain_R", "ocr_loss_R",
           "atac_repro_gain_L", "atac_repro_loss_L", "atac_repro_gain_R", "atac_repro_loss_R"]:
    iv = load_bed(os.path.join(BEDS, nm + ".bed"))
    out_cols["n_" + nm] = count_overlaps(iv, nm)
# hyper/hypo union counts (HZ leaf/root, 3 contexts union)
for tis, tag in [("Leaf", "Y"), ("Root", "R")]:
    for kind in ["hyperDT4", "hypoDT4"]:
        u = {}
        for ctx in ["CHH", "CHG", "CpG"]:
            iv = load_bed(os.path.join(BEDS, f"dmr_HZ_{tag}_{ctx}_{kind}.bed"))
            for c, items in iv.items():
                u.setdefault(c, []).extend(items)
        u = merge_dict(u)
        out_cols[f"n_dmr_HZ_{tag}_{kind}"] = count_overlaps(u, f"HZ_{tag}_{kind}")

# ---- assemble ---------------------------------------------------------------
out = reg[["region_id", "group", "chrom", "start", "end", "size"]].copy()
out["annot_class"] = annot_class
for k, v in out_cols.items():
    out[k] = v
for k in out.columns:
    if k.startswith("cov_") or k.startswith("ATAC_"):
        out[k] = out[k].round(6)
    if k.startswith("n_"):
        out[k] = out[k].astype(np.int32)
out.to_csv(OUT, sep="\t", index=False)
log("wrote", OUT, out.shape)
log(out.head(3).T)
