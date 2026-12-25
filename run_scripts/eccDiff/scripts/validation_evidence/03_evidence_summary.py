#!/usr/bin/env python3
"""
03_evidence_summary.py — 汇总 01(junction 支持) + 02(覆盖判据) + 位点注释,
输出每位点一行的综合证据表 out/evidence_summary.tsv
"""
import os
import evidence_common as C

GROUPS = {
    "ct_L":  ["ct_L1", "ct_L2"], "dt4_L": ["dt4_L1", "dt4_L2"],
    "ct_R":  ["ct_R1", "ct_R2"], "dt4_R": ["dt4_R1", "dt4_R2"],
}


def load_tsv(path):
    rows = []
    with open(path) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            p = line.rstrip("\n").split("\t")
            rows.append(dict(zip(header, p)))
    return rows


def main():
    loci = C.load_loci()
    js = load_tsv(os.path.join(C.OUT, "junction_support_locus.tsv"))
    cov = load_tsv(os.path.join(C.OUT, "coverage_profile.tsv"))
    out_path = os.path.join(C.OUT, "evidence_summary.tsv")
    cols = ["region_id", "chrom", "tier", "repeat_class", "F_copies",
            "R_copies", "cm_size", "ce2_size",
            "size_ce2_vs_cm_flag",
            "n_soft_detect", "soft_detected",
            "sup_dt4_L", "sup_dt4_R", "sup_ct_L", "sup_ct_R",
            "top_cov_group",
            "core_mean_ct_L", "core_mean_dt4_L", "core_mean_ct_R", "core_mean_dt4_R",
            "frac_nonzero_dt4_pos", "ratio_mid_edge_dt4_pos",
            "ratio_core_flank_dt4_pos", "flank_mean_dt4_pos"]
    with open(out_path, "w") as out:
        out.write("\t".join(cols) + "\n")
        for r in loci:
            rid = r["region_id"]
            # ---- junction (跨软件汇总) ----
            sw_det, sup = [], {k: 0.0 for k in ["ct_L", "dt4_L", "ct_R", "dt4_R"]}
            colmap = {"sum_ct_Leaf": "ct_L", "sum_dt4_Leaf": "dt4_L",
                      "sum_ct_Root": "ct_R", "sum_dt4_Root": "dt4_R"}
            for row in js:
                if row["region_id"] != rid:
                    continue
                if int(row["n_samples"]) > 0:
                    sw_det.append(row["software"])
                for col, k in colmap.items():
                    sup[k] += float(row[col])
            # ---- coverage 分组均值 ----
            def gmean(field, samples):
                vals = [float(cw[field]) for cw in cov
                        if cw["region_id"] == rid and cw["sample"] in samples]
                return sum(vals) / len(vals) if vals else float("nan")
            gm = {g: gmean("core_mean", ss) for g, ss in GROUPS.items()}
            pos_g = max(gm, key=lambda g: gm[g] if gm[g] == gm[g] else -1)
            pos_samples = GROUPS[pos_g]
            size_flag = ("CE2<<CM" if (r["ce2_size"] and r["cm_size"]
                                       and r["ce2_size"] < 0.2 * r["cm_size"])
                         else "一致" if (r["ce2_size"] and r["cm_size"]
                                        and abs(r["ce2_size"] - r["cm_size"]) <= 50)
                         else "CE2<CM")
            def avg_flank(samples):
                vals = []
                for cw in cov:
                    if cw["region_id"] != rid or cw["sample"] not in samples:
                        continue
                    vals.append((float(cw["left_flank_mean"])
                                 + float(cw["right_flank_mean"])) / 2)
                return sum(vals) / len(vals) if vals else float("nan")
            row = [
                rid, r["chrom"], r["tier"], r["repeat_class"],
                r["F_copies"], r["R_copies"], r["cm_size"],
                r["ce2_size"] if r["ce2_size"] else "",
                size_flag,
                len(sw_det), ";".join(sw_det),
                int(sup["dt4_L"]), int(sup["dt4_R"]),
                int(sup["ct_L"]), int(sup["ct_R"]),
                pos_g + "(x%.0f)" % gm[pos_g] if gm[pos_g] == gm[pos_g] else "",
                _r(gm["ct_L"]), _r(gm["dt4_L"]), _r(gm["ct_R"]), _r(gm["dt4_R"]),
                _r(gmean("frac_nonzero", pos_samples)),
                _r(gmean("ratio_mid_over_edge", pos_samples)),
                _r(gmean("ratio_core_over_flank", pos_samples)),
                _r(avg_flank(pos_samples)),
            ]
            out.write("\t".join(str(x) for x in row) + "\n")
    print("[03] done ->", out_path)


def _r(x):
    return x if x == x else ""  # NaN -> ""


if __name__ == "__main__":
    main()
