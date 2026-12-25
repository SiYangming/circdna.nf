#!/usr/bin/env python3
"""
evidence_common.py — 12 个验证位点元数据 + 数据路径
运行于服务器: ~/PlanteccDNADB/eccDiff (scripts/validation_evidence/)
"""
import os, re

BASE = "/home/siyangming/PlanteccDNADB/eccDiff"
RESULT = os.path.join(BASE, "out", "results", "report_tables")
ECC = "/home/siyangming/PlanteccDNADB/eccDNA_results/Oryza_sativa"
OUT = os.path.join(BASE, "out", "validation_evidence")
FIG = os.path.join(BASE, "out", "figures", "validation_evidence")
SAMTOOLS = "/home/siyangming/miniforge3/envs/eccEvolution/bin/samtools"

PRIMERS = os.path.join(RESULT, "validation_primers_recommended.tsv")
RINGFA = os.path.join(RESULT, "validation_candidate_ring_intervals.fa")

# (ecc_name, tissue, condition) —— 与 analysis/config.json 一致
SAMPLES = {
    "ct_L1":  ("ecc-ct-L1",  "Leaf", "CT"),
    "ct_L2":  ("ecc-ct-L2",  "Leaf", "CT"),
    "ct_R1":  ("ecc-ct-R1",  "Root", "CT"),
    "ct_R2":  ("ecc-ct-R2",  "Root", "CT"),
    "dt4_L1": ("ecc-dt4-L1", "Leaf", "DT4"),
    "dt4_L2": ("ecc-dt4-L2", "Leaf", "DT4"),
    "dt4_R1": ("ecc-dt4-R1", "Root", "DT4"),
    "dt4_R2": ("ecc-dt4-R2", "Root", "DT4"),
}
ORDER = ["ct_L1", "ct_L2", "dt4_L1", "dt4_L2", "ct_R1", "ct_R2", "dt4_R1", "dt4_R2"]

# 每软件 per-sample 原始输出 (相对 ECC)
SOFTWARE = {
    # key: dir 相对路径, 文件名模板, support 列号(1-based, 无则 0)
    "CircleMap": ("circlemap/repeats", "{name}_circularDNA_repeats_coordinates.bed", 4),
    "CIRCexplorer2": ("circexplorer2", "{name}.bed", None),
    "find_circ": ("find_circ", "{name}_find_circ.bed", 5),
    "CircleFinder": ("circlefinder", "{name}.microDNA-JT.txt", 4),
}


def load_loci():
    """读取 12 个验证位点 (validation_primers_recommended.tsv) 并附 CM/CE2 区间。
    返回 list[dict]: region_id, chrom, tier, repeat_class, F_copies, R_copies,
                     cm_a, cm_b, cm_size, ce2_a, ce2_b, ce2_size
    """
    rows = []
    with open(PRIMERS) as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(header)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < len(header):
                continue
            rid = p[idx["region_id"]]
            m = re.match(r"(\S+):(\d+)-(\d+)", rid)
            if not m:
                continue
            chrom, a, b = m.group(1), int(m.group(2)), int(m.group(3))
            bp = p[idx["breakpoint"]].split("-")
            rows.append({
                "region_id": rid,
                "chrom": chrom,
                "tier": p[idx["tier"]],
                "cm_a": a, "cm_b": b,
                "cm_size": b - a + 1,
                "ce2_a": int(bp[0]) if bp[0] else None,
                "ce2_b": int(bp[1]) if len(bp) > 1 and bp[1] else None,
                "repeat_class": p[idx["repeat_class"]],
                "F_copies": p[idx["F_copies"]],
                "R_copies": p[idx["R_copies"]],
            })
    for r in rows:
        if r["ce2_a"] is not None and r["ce2_b"] is not None:
            r["ce2_size"] = abs(r["ce2_b"] - r["ce2_a"]) + 1
        else:
            r["ce2_size"] = None
    return rows


def software_path(sw_name, ecc_name):
    d, tmpl, _ = SOFTWARE[sw_name]
    return os.path.join(ECC, d, tmpl.format(name=ecc_name))


def bam_path(sample_key):
    ecc_name = SAMPLES[sample_key][0]
    return os.path.join(ECC, "markduplicates", "bam", ecc_name + ".md.bam")


if __name__ == "__main__":
    for r in load_loci():
        print(r)
