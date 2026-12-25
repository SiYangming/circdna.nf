#!/usr/bin/env python3
"""
01_junction_support.py — 从 3 种软件 × 8 样本的【原始】输出中重新匹配 12 个验证位点，
统计每个位点每个样本的 junction 检出数与支持 reads，用于复核报告/候选表中的支持数据。

输出:
  out/junction_support_raw.tsv      locus × software × sample 明细
  out/junction_support_locus.tsv    每位点跨软件/跨样本汇总
判据: 位点 CM 区间或 CE2 区间坐标同时与软件检出坐标相差 <= TOL bp 即算匹配。
"""
import os, sys
import evidence_common as C

TOL = 200  # 与指南合并容差一致


def iter_rows(path, support_col):
    with open(path) as fh:
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 3:
                continue
            try:
                chrom, s, e = p[0], int(p[1]), int(p[2])
            except ValueError:
                continue
            sup = 0.0
            if support_col and len(p) >= support_col:
                try:
                    sup = float(p[support_col - 1])
                except ValueError:
                    sup = 0.0
            yield chrom, s, e, sup


def matches(chrom, s, e, locus):
    if chrom != locus["chrom"]:
        return False
    cands = [(locus["cm_a"], locus["cm_b"])]
    if locus["ce2_a"] is not None:
        cands.append((locus["ce2_a"], locus["ce2_b"]))
    for a, b in cands:
        if abs(s - a) <= TOL and abs(e - b) <= TOL:
            return True
    return False


def main():
    os.makedirs(C.OUT, exist_ok=True)
    loci = C.load_loci()
    raw_rows = []
    for sw in C.SOFTWARE:
        supcol = C.SOFTWARE[sw][2]
        for sid in C.ORDER:
            ecc_name, tissue, cond = C.SAMPLES[sid]
            path = C.software_path(sw, ecc_name)
            hit_support = {r["region_id"]: [0, 0.0] for r in loci}  # n, support
            for chrom, s, e, sup in iter_rows(path, supcol):
                for r in loci:
                    if matches(chrom, s, e, r):
                        hit_support[r["region_id"]][0] += 1
                        hit_support[r["region_id"]][1] += sup
            for r in loci:
                n, sup = hit_support[r["region_id"]]
                raw_rows.append([r["region_id"], sw, sid, tissue, cond,
                                 n, sup, ecc_name, path])

    with open(os.path.join(C.OUT, "junction_support_raw.tsv"), "w") as out:
        out.write("region_id\tsoftware\tsample\ttissue\tcondition\t"
                  "n_junctions\tsupport_reads\tecc_name\tpath\n")
        for row in raw_rows:
            out.write("\t".join(str(x) for x in row) + "\n")

    # 汇总: 每 locus × software: 检出样本数 + 分组 support 和
    with open(os.path.join(C.OUT, "junction_support_locus.tsv"), "w") as out:
        out.write("region_id\tchrom\ttier\tsoftware\tn_samples\tsamples\t"
                  "sum_ct_Leaf\tsum_dt4_Leaf\tsum_ct_Root\tsum_dt4_Root\n")
        for r in loci:
            for sw in C.SOFTWARE:
                det = [x for x in raw_rows
                       if x[0] == r["region_id"] and x[1] == sw and x[5] > 0]
                def gsum(cond, tissue):
                    return sum(x[6] for x in det
                               if x[4] == cond and x[3] == tissue)
                out.write("\t".join([
                    r["region_id"], r["chrom"], r["tier"], sw,
                    str(len(det)), ";".join(x[2] for x in det),
                    str(gsum("CT", "Leaf")), str(gsum("DT4", "Leaf")),
                    str(gsum("CT", "Root")), str(gsum("DT4", "Root"))]) + "\n")
    print("[01] done ->", os.path.join(C.OUT, "junction_support_raw.tsv"))


if __name__ == "__main__":
    main()
