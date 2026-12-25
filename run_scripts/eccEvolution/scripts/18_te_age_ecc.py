#!/usr/bin/env python3
"""18_te_age_ecc.py -- ecc 位点内的 LTR 反转座子年龄 vs 严格互斥背景

修复口径（2026-12-17）：
  - JC69 校正：K = -0.75 * ln(1 - 4/3 * p)，p = 1 - ltr_similarity/100；
    age_myr = K / (2 * MU) / 1e6，统一 MU=1.3e-8（Ma & Bennetzen 2004）
  - ltrharvest 默认 -similar 85 -> p<=0.15 为检测上限（age≈6.67 Myr），标记 is_censored
  - 实验组/背景组严格互斥（LTR 级别）：背景窗口只取非 ecc 窗口，再排除任何与 ecc 重叠的 LTR；
    非 ecc 窗口不足时回退为“全部非 ecc LTR”，仍保持严格互斥；无背景时不伪造对照
  - 主检验：n_ecc>=30 且 n_bg>=30 的 genome_key 做 MWU + BH-FDR（q_bh）
  - 不满足主检验阈值的 genome_key：不做主检验，额外提供探索性 KS（ecc LTR vs 全基因组 LTR 年龄分布，非独立参考）
  - 双单倍型 hap1/hap2 各自作为 genome_key 条目分别纳入，不合并、不只保留 hap1

输出：
  out/te_age_ecc_vs_bg.tsv                   每 genome_key 统计（含 q_bh/test_status/KS）
  out/te_age_ecc_vs_bg_samples.tsv.gz        每条 LTR（含 ltr_id/chrom/start/end/is_censored）
  out/te_age_ecc_vs_bg_exploratory_ks.tsv    主检验不足物种的探索性 KS 结果
"""
from __future__ import annotations

import argparse
import math
import os
import re

import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, ks_2samp

MU = 1.3e-8
MIN_N_TEST = 30
SIM = re.compile(r"ltr_similarity=([0-9.]+)")
SEED = 42
MAX_DIV_CENSOR = 0.15  # ltrharvest default -similar 85


def _evo_paths():
    import os
    from pathlib import Path
    d = Path(__file__).resolve().parent
    for _ in range(10):
        if (d / "03 整合草稿").is_dir() and (d / "00_theme.R").exists():
            break
        nd = d.parent
        if nd == d:
            break
        d = nd
    root = d / "02 萃取" / "eccEvolution"
    if not root.is_dir():
        root = Path("/home/siyangming/PlanteccDNADB/eccEvolution")
    root = Path(os.environ.get("ECCEVO_ROOT", str(root)))
    fig = root / "out"
    return root, fig


_ROOT, _FIG = _evo_paths()


def merge_intervals(starts: np.ndarray, ends: np.ndarray):
    if len(starts) == 0:
        return np.array([], dtype=np.int64), np.array([], dtype=np.int64)
    order = np.argsort(starts, kind="mergesort")
    s = starts[order].astype(np.int64)
    e = ends[order].astype(np.int64)
    cm = np.maximum.accumulate(e)
    new = np.empty(len(s), dtype=bool)
    new[0] = True
    new[1:] = s[1:] > cm[:-1]
    idx = np.flatnonzero(new)
    return s[idx], np.maximum.reduceat(e, idx)


def read_sizes(root: str, gkey: str):
    sizes = {}
    order = []
    with open(os.path.join(root, "work", "chrom_sizes", f"{gkey}.sizes")) as fh:
        for line in fh:
            if line.strip():
                c, n = line.split("\t")[:2]
                sizes[c] = int(n)
                order.append(c)
    return sizes, order


def jc69_age(div: float, mu: float = MU):
    p = min(max(float(div), 0.0), 0.749999)
    k = -0.75 * math.log(1.0 - 4.0 / 3.0 * p)
    return k, k / (2.0 * mu) / 1e6


def parse_te_age(root: str, gkey: str, chrom_order):
    """返回 DataFrame(chrom, start, end, divergence, jc69_distance, age_myr, is_censored)"""
    te_dir = os.path.join(root, "work", "te_age")
    files = [f for f in os.listdir(te_dir)
             if f.endswith(".ltrdigest.gff3") and
             (f == f"{gkey}.ltrdigest.gff3" or f.startswith(gkey + "."))]
    rows = []
    for fn in sorted(files):
        tag = fn[: -len(".ltrdigest.gff3")]
        if tag == gkey:
            def res(seqid, _order=chrom_order):
                m = re.match(r"seq(\d+)$", seqid)
                if m is None:
                    return seqid
                i = int(m.group(1))
                return _order[i] if i < len(_order) else None
        else:
            fixed = tag[len(gkey) + 1:]

            def res(_seqid, _fixed=fixed):
                return _fixed
        with open(os.path.join(te_dir, fn)) as fh:
            for line in fh:
                if line.startswith("#") or "\t" not in line:
                    continue
                f = line.rstrip("\n").split("\t")
                if len(f) < 9 or f[2] != "LTR_retrotransposon":
                    continue
                m = SIM.search(f[8])
                if not m:
                    continue
                sim = float(m.group(1))
                div = max(0.0, 1.0 - sim / 100.0)
                chrom = res(f[0])
                if chrom is None:
                    continue
                k, age = jc69_age(div, MU)
                rows.append((chrom, int(f[3]) - 1, int(f[4]), div, k, age,
                             div >= MAX_DIV_CENSOR - 1e-6))
    return pd.DataFrame(rows, columns=["chrom", "start", "end", "divergence",
                                       "jc69_distance", "age_myr", "is_censored"])


def hits_overlap(df_ltr, interval_map):
    """返回与 interval_map（chrom -> merged(starts, ends)）有重叠的 LTR 布尔数组"""
    hit = np.zeros(len(df_ltr), dtype=bool)
    for c, g in df_ltr.groupby("chrom", sort=False):
        iv = interval_map.get(c)
        if iv is None:
            continue
        ms, me = iv
        ss = g["start"].to_numpy()
        ee = g["end"].to_numpy()
        j = np.searchsorted(ms, ee, side="left") - 1
        ok = np.zeros(len(g), dtype=bool)
        pos = j >= 0
        ok[pos] = me[j[pos]] > ss[pos]
        hit[g.index.to_numpy()] = ok
    return hit


def bh_adjust(pvals: np.ndarray) -> np.ndarray:
    p = np.asarray(pvals, dtype=float)
    q = np.full_like(p, np.nan)
    ok = ~np.isnan(p)
    if ok.sum() == 0:
        return q
    pv = p[ok]
    order = np.argsort(pv)
    m = len(pv)
    ranked = pv[order] * m / np.arange(1, m + 1)
    ranked = np.minimum.accumulate(ranked[::-1])[::-1]
    qv = np.empty(m, dtype=float)
    qv[order] = np.minimum(ranked, 1.0)
    q[ok] = qv
    return q


def sig_from_q(q):
    if pd.isna(q):
        return "NA"
    if q < 0.001:
        return "***"
    if q < 0.01:
        return "**"
    if q < 0.05:
        return "*"
    return "ns"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(_ROOT))
    ap.add_argument("--max-span", type=int, default=10000,
                    help="参与分析的 ecc 区间最大长度（bp）")
    ap.add_argument("--max-bg-sample", type=int, default=200000,
                    help="背景随机窗口最多抽多少个 ecc 位点")
    args = ap.parse_args()
    root = args.root
    outdir = str(_FIG)
    rng = np.random.default_rng(SEED)

    smap = pd.read_csv(os.path.join(root, "config", "species_map.tsv"), sep="\t")
    gkey_to_sp = dict(zip(smap["genome_key"], smap["species_dir"]))
    hap_flag = dict(zip(smap["genome_key"], smap["is_haplotype"].fillna(0).astype(int)))

    stat_rows, sample_parts = [], []
    for gk in smap["genome_key"]:
        sp = gkey_to_sp.get(gk, gk)
        is_hap = hap_flag.get(gk, 0)
        display = sp
        if is_hap and re.search(r"_hap\d+$", gk):
            display = f"{sp} ({gk.rsplit('_', 1)[1]})"
        ecc_p = os.path.join(root, "in", "ecc_loci", f"{gk}.tsv")
        if not os.path.exists(ecc_p):
            print(f"[18] {gk}: 无 ecc 位点表，记录 missing_input")
            stat_rows.append(dict(
                genome_key=gk, species=sp, display_label=display,
                is_haplotype=is_hap, level="genome_key",
                n_loci_used=0, n_ltr=0, n_ltr_ecc=0, n_ltr_bg=0,
                median_age_ecc=np.nan, median_age_bg=np.nan,
                mean_age_ecc=np.nan, mean_age_bg=np.nan, median_delta=np.nan,
                p_mwu=np.nan, q_bh=np.nan, sig_q="NA",
                test_status="missing_input", test_type="none",
                bg_mode="missing_input", n_ltr_non_ecc=0,
                n_ltr_overlap_raw=0, ks_stat=np.nan, ks_p=np.nan,
                frac_censored_ecc=np.nan, frac_censored_bg=np.nan))
            continue

        sizes, order = read_sizes(root, gk)
        ltr = parse_te_age(root, gk, order)
        if ltr.empty:
            print(f"[18] {gk}: 无 LTR 记录，跳过")
            continue
        ltr = ltr[ltr["chrom"].isin(sizes)].reset_index(drop=True)
        ltr["ltr_id"] = (ltr["chrom"].astype(str) + ":" + ltr["start"].astype(str)
                         + "-" + ltr["end"].astype(str))

        ecc = pd.read_csv(ecc_p, sep="\t", usecols=["chrom", "start", "end"],
                          dtype={"chrom": str})
        raw_hit = ecc["chrom"].isin(sizes).mean()
        if raw_hit < 0.99:
            ecc["chrom"] = ecc["chrom"].str.replace(r"\.\d+$", "", regex=True)
        ecc = ecc[ecc["chrom"].isin(sizes)].copy()
        ecc["len"] = ecc["end"] - ecc["start"]
        ecc = ecc[(ecc["len"] > 0) & (ecc["len"] <= args.max_span)].reset_index(drop=True)
        if ecc.empty:
            print(f"[18] {gk}: 过滤后无 ecc 区间，跳过")
            continue

        # ---- 观测组：与 ecc 区间重叠的 LTR ----
        ecc_map = {}
        for c, g in ecc.groupby("chrom", sort=False):
            ecc_map[c] = merge_intervals(g["start"].to_numpy(), g["end"].to_numpy())
        in_ecc = hits_overlap(ltr, ecc_map)

        # ---- 背景组：严格互斥；不再退回与 ecc 重叠的随机窗口 ----
        def draw_windows(k: int):
            idx = rng.integers(0, len(ecc), k)
            up = ecc.iloc[idx]
            clen = up["chrom"].map(sizes).to_numpy()
            valid = clen > up["len"].to_numpy()
            up = up[valid].reset_index(drop=True)
            clen = clen[valid]
            start_max = clen - up["len"].to_numpy()
            rs = np.floor(rng.random(len(up)) * (start_max + 1)).astype(np.int64)
            return pd.DataFrame({"chrom": up["chrom"].to_numpy(), "start": rs,
                                 "end": rs + up["len"].to_numpy()})

        n_bg = min(len(ecc), args.max_bg_sample)
        cand = draw_windows(n_bg * 20)
        in_ecc_cand = hits_overlap(cand, ecc_map)
        bg_cand = cand.loc[~in_ecc_cand].reset_index(drop=True)
        if len(bg_cand) >= 500 and len(bg_cand) >= 0.2 * n_bg:
            bg = bg_cand.sample(n=min(len(bg_cand), n_bg * 2), random_state=SEED).reset_index(drop=True)
            bg_map = {}
            for c, g in bg.groupby("chrom", sort=False):
                bg_map[c] = merge_intervals(g["start"].to_numpy(), g["end"].to_numpy())
            in_bg_raw = hits_overlap(ltr, bg_map)
            in_bg = in_bg_raw & ~in_ecc
            bg_mode = "non-ecc windows (LTR-disjoint)"
        else:
            in_bg_raw = ~in_ecc
            in_bg = ~in_ecc
            if in_bg.sum() == 0:
                bg_mode = "no background (ecc covers all LTRs)"
            else:
                bg_mode = "all non-ecc LTRs"

        overlap_both = int((in_ecc & in_bg).sum())
        if overlap_both != 0:
            raise AssertionError(f"{gk}: background LTR overlaps ecc LTR: {overlap_both}")
        n_ltr_non_ecc = int((~in_ecc).sum())
        n_ltr_overlap_raw = int((in_ecc & in_bg_raw).sum()) if bg_mode.startswith("non-ecc") else 0

        a_df = ltr.loc[in_ecc]
        b_df = ltr.loc[in_bg]
        a = a_df["age_myr"].to_numpy()
        b = b_df["age_myr"].to_numpy()
        tested = len(a) >= MIN_N_TEST and len(b) >= MIN_N_TEST
        if tested:
            p = float(mannwhitneyu(a, b, alternative="two-sided", method="asymptotic").pvalue)
            test_status = "tested"
            test_type = "mwu_bh"
            ks_stat = np.nan
            ks_p = np.nan
        else:
            p = np.nan
            if len(a) == 0:
                test_status = "no_ecc_ltr"
            elif len(b) == 0:
                test_status = "no_background"
            else:
                test_status = "insufficient_n"
            test_type = "ks_exploratory"
            if len(a) >= 1:
                res = ks_2samp(a, ltr["age_myr"].to_numpy(), alternative="two-sided")
                ks_stat, ks_p = float(res.statistic), float(res.pvalue)
            else:
                ks_stat, ks_p = np.nan, np.nan

        med_a = float(np.median(a)) if len(a) else np.nan
        med_b = float(np.median(b)) if len(b) else np.nan
        row = dict(
            genome_key=gk, species=sp, display_label=display,
            is_haplotype=is_hap, level="genome_key",
            n_loci_used=len(ecc), n_ltr=len(ltr),
            n_ltr_ecc=int(len(a)), n_ltr_bg=int(len(b)),
            median_age_ecc=med_a, median_age_bg=med_b,
            mean_age_ecc=float(np.mean(a)) if len(a) else np.nan,
            mean_age_bg=float(np.mean(b)) if len(b) else np.nan,
            median_delta=(med_a - med_b) if (len(a) and len(b)) else np.nan,
            p_mwu=p, q_bh=np.nan, sig_q="NA",
            test_status=test_status, test_type=test_type,
            bg_mode=bg_mode, n_ltr_non_ecc=n_ltr_non_ecc,
            n_ltr_overlap_raw=n_ltr_overlap_raw,
            ks_stat=ks_stat, ks_p=ks_p,
            frac_censored_ecc=float(a_df["is_censored"].mean()) if len(a_df) else np.nan,
            frac_censored_bg=float(b_df["is_censored"].mean()) if len(b_df) else np.nan,
        )
        stat_rows.append(row)

        sample_parts.append(pd.DataFrame({
            "genome_key": gk, "species": sp, "set": "ecc",
            "ltr_id": a_df["ltr_id"].to_numpy(),
            "chrom": a_df["chrom"].to_numpy(),
            "start": a_df["start"].to_numpy(),
            "end": a_df["end"].to_numpy(),
            "age_myr": a, "is_censored": a_df["is_censored"].to_numpy()}))
        sample_parts.append(pd.DataFrame({
            "genome_key": gk, "species": sp, "set": "background",
            "ltr_id": b_df["ltr_id"].to_numpy(),
            "chrom": b_df["chrom"].to_numpy(),
            "start": b_df["start"].to_numpy(),
            "end": b_df["end"].to_numpy(),
            "age_myr": b, "is_censored": b_df["is_censored"].to_numpy()}))
        print(f"[18] {gk:<30} loci={len(ecc):>9} ltr={len(ltr):>8} "
              f"ecc_ltr={len(a):>8} bg_ltr={len(b):>8} "
              f"med ecc={med_a:5.2f} bg={med_b:5.2f} p={p:.2e} "
              f"status={test_status} mode={bg_mode}")

    stat = pd.DataFrame(stat_rows)
    # BH-FDR 只作用于通过主检验阈值的 genome_key 条目（含 hap1/hap2）
    q = bh_adjust(stat["p_mwu"].to_numpy(dtype=float))
    stat["q_bh"] = q
    stat["sig_q"] = [sig_from_q(x) if st == "tested" else "NA"
                     for x, st in zip(q, stat["test_status"])]

    if sample_parts:
        samples = pd.concat(sample_parts, ignore_index=True)
        # 断言两组 ltr_id 互斥
        ecc_ids = set(samples.loc[samples["set"] == "ecc", "ltr_id"])
        bg_ids = set(samples.loc[samples["set"] == "background", "ltr_id"])
        if ecc_ids & bg_ids:
            raise AssertionError(f"LTR sets overlap: {len(ecc_ids & bg_ids)}")
    else:
        samples = pd.DataFrame(columns=["genome_key", "species", "set", "ltr_id",
                                        "chrom", "start", "end", "age_myr", "is_censored"])

    os.makedirs(outdir, exist_ok=True)
    stat.to_csv(os.path.join(outdir, "te_age_ecc_vs_bg.tsv"), sep="\t", index=False)
    samples.to_csv(os.path.join(outdir, "te_age_ecc_vs_bg_samples.tsv.gz"),
                   sep="\t", index=False, compression="gzip")
    expl = stat.loc[stat["test_type"] == "ks_exploratory",
                    ["genome_key", "display_label", "n_ltr", "n_ltr_ecc", "n_ltr_bg",
                     "test_status", "ks_stat", "ks_p", "bg_mode"]].copy()
    expl = expl.rename(columns={"display_label": "species"})
    expl["ks_note"] = "exploratory KS vs all genome LTRs (not independent background)"
    expl.to_csv(os.path.join(outdir, "te_age_ecc_vs_bg_exploratory_ks.tsv"),
                sep="\t", index=False)
    print(f"[18] 完成：{len(stat)} 个 genome_key；主检验 {int((stat['test_status']=='tested').sum())} 个，"
          f"探索性 KS {len(expl)} 个")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
