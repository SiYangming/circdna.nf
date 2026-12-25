#!/usr/bin/env python3
"""
02_coverage_profile.py — 用 samtools depth（索引区域提取）计算 12 个验证位点 CM 区间
在各样本中位点内部/边界的 read 深度分布，作为“是否整环被覆盖”的独立判据。

输出:
  out/coverage_profile.tsv     每 locus × sample 的深度/均匀性指标
  out/coverage_bins.tsv        每 locus × sample 的 100 bp 平均深度曲线（供画图）
判读原则:
  - 真环(整段被滚环扩增) → 位点内部覆盖相对均匀(frac_nonzero 高、中段/边缘≈1)，
    且显著高于两侧翼(flank≈0)；
  - 边界堆积型 → 深度集中在两断点附近窄窗、中段接近 0 → 假阳性/环长高不确定风险。
"""
import os, subprocess
import numpy as np
import evidence_common as C

PAD = 2000          # 侧翼长度
WFLANK = 2000
EDGE = 300          # 内部“边缘”窄窗(断点附近)


def fetch_depth(bam, chrom, a, b):
    """a,b 为 1-based 闭区间; 返回 dict{pos:depth} (pos 1-based)。"""
    lo, hi = max(1, a), b
    reg = f"{chrom}:{lo}-{hi}"
    cmd = [C.SAMTOOLS, "depth", "-a", "-d", "200000", "-r", reg, bam]
    out = subprocess.run(cmd, capture_output=True, text=True, check=True).stdout
    d = {}
    for line in out.splitlines():
        _, p, dep = line.split("\t")
        d[int(p)] = int(dep)
    return d


def metrics(locus, sample):
    chrom = locus["chrom"]
    a, b = locus["cm_a"], locus["cm_b"]
    bam = C.bam_path(sample)
    d = fetch_depth(bam, chrom, a - PAD, b + PAD)

    def mean(arr):
        return float(np.mean(arr)) if len(arr) else 0.0

    core = np.array([d.get(p, 0) for p in range(a, b + 1)], dtype=float)
    lflank = np.array([d.get(p, 0) for p in range(a - WFLANK, a)], dtype=float)
    rflank = np.array([d.get(p, 0) for p in range(b + 1, b + WFLANK + 1)], dtype=float)

    nz = core[core > 0]
    n_nonzero = int((core > 0).sum())
    frac_nonzero = n_nonzero / core.size
    # 内部三段: 左边缘300 / 中段 / 右边缘300
    le = core[:EDGE]
    re = core[-EDGE:]
    mid = core[EDGE:-EDGE] if core.size > 2 * EDGE else core
    m_mid, m_edge = mean(mid), mean(np.concatenate([le, re])) if le.size and re.size else mean(core)
    ratio_mid_edge = (m_mid / m_edge) if m_edge > 0 else float("nan")

    core_mean = mean(core)
    core_nz_mean = mean(nz)
    cv_nz = float(np.std(nz) / np.mean(nz)) if len(nz) else float("nan")
    lf, rf = mean(lflank), mean(rflank)
    flank = (lf + rf) / 2 if (lf + rf) > 0 else 0.0
    ratio_core_flank = (core_mean / flank) if flank > 0 else float("nan")

    return {
        "region_id": locus["region_id"], "chrom": chrom, "cm_a": a, "cm_b": b,
        "size": b - a + 1, "sample": sample,
        "tissue": C.SAMPLES[sample][1], "condition": C.SAMPLES[sample][2],
        "core_mean": round(core_mean, 2), "core_mean_nonzero": round(core_nz_mean, 2),
        "frac_nonzero": round(frac_nonzero, 4), "cv_nonzero": round(cv_nz, 3),
        "mid_mean": round(m_mid, 2), "edge300_mean": round(m_edge, 2),
        "ratio_mid_over_edge": round(ratio_mid_edge, 3),
        "left_flank_mean": round(lf, 2), "right_flank_mean": round(rf, 2),
        "ratio_core_over_flank": round(ratio_core_flank, 3),
    }


def bins_profile(locus, sample):
    """100bp 平均深度, 从 a-1000..b+1000。返回 [(pos_start, mean)]"""
    chrom = locus["chrom"]
    a, b = locus["cm_a"], locus["cm_b"]
    bam = C.bam_path(sample)
    d = fetch_depth(bam, chrom, a - 1000, b + 1000)
    lo = a - 1000
    rows = []
    for s in range(lo, b + 1000, 100):
        e = min(s + 99, b + 1000)
        arr = np.array([d.get(p, 0) for p in range(s, e + 1)], dtype=float)
        rows.append((s, float(np.mean(arr))))
    return rows


def main():
    os.makedirs(C.OUT, exist_ok=True)
    loci = C.load_loci()
    prof_rows, bin_rows = [], []
    for r in loci:
        for sid in C.ORDER:
            m = metrics(r, sid)
            prof_rows.append(m)
            for s, mv in bins_profile(r, sid):
                bin_rows.append([r["region_id"], sid, s, round(mv, 2)])
        print(f"  [{r['region_id']}] done", flush=True)

    cols = ["region_id", "chrom", "cm_a", "cm_b", "size", "sample", "tissue",
            "condition", "core_mean", "core_mean_nonzero", "frac_nonzero",
            "cv_nonzero", "mid_mean", "edge300_mean", "ratio_mid_over_edge",
            "left_flank_mean", "right_flank_mean", "ratio_core_over_flank"]
    with open(os.path.join(C.OUT, "coverage_profile.tsv"), "w") as out:
        out.write("\t".join(cols) + "\n")
        for m in prof_rows:
            out.write("\t".join(str(m[c]) for c in cols) + "\n")
    with open(os.path.join(C.OUT, "coverage_bins.tsv"), "w") as out:
        out.write("region_id\tsample\tbin_start\tmean_depth\n")
        for row in bin_rows:
            out.write("\t".join(map(str, row)) + "\n")
    print("[02] done")


if __name__ == "__main__":
    main()
