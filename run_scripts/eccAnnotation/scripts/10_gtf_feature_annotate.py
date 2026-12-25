#!/usr/bin/env python3
"""10_gtf_feature_annotate.py -- 对 2.3 调研表的全部 31 类 GTF/GFF feature 做逐位点注释。

坐标约定：GTF/GFF3 输入为 1-based closed [start,end]；读取时转换为 0-based half-open [start-1,end)，
以便与 BED (0-based half-open) 位点坐标精确计算 overlap_bp。

输出：
  work/gtf_features/{genome_key}.uid_features.tsv.gz
      uid + 31 列 GTF_ov_<feature>_bp + GTF_feature_main + GTF_feature_detail
  out/gtf_feature_summary.tsv
      genome_key, level(unique), feature, n_loci, n_overlap, frac, total_bp
并在 out/{genome_key}_annotated.tsv.gz 追加同样 33 列（不覆盖原列；原子替换）。
"""
from __future__ import annotations

import argparse
import csv
import gzip
import re
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lib_anno import OUT, ROOT, WORK, load_reference_map, open_maybe_gz, strip_version

# 2.3 调研表并集（31 类）；列顺序固定，便于跨物种拼接
FEATURES = [
    "exon",
    "noncoding_exon",
    "CDS",
    "five_prime_UTR",
    "three_prime_UTR",
    "start_codon",
    "stop_codon",
    "intron",
    "gene",
    "transcript",
    "mRNA",
    "ncRNA_gene",
    "ncRNA",
    "lnc_RNA",
    "tRNA",
    "rRNA",
    "snRNA",
    "snoRNA",
    "pre_miRNA",
    "SRP_RNA",
    "RNase_MRP_RNA",
    "predicted_gene",
    "pseudogene",
    "pseudogenic_transcript",
    "cDNA_match",
    "sequence_feature",
    "biological_region",
    "region",
    "chromosome",
    "scaffold",
    "supercontig",
]

# 主分类优先级（高 -> 低）；组装区域类不参与 main（仅入列与 detail）
PRIORITY = [
    "five_prime_UTR",
    "three_prime_UTR",
    "start_codon",
    "stop_codon",
    "CDS",
    "exon",
    "noncoding_exon",
    "intron",
    "tRNA",
    "rRNA",
    "lnc_RNA",
    "snRNA",
    "snoRNA",
    "pre_miRNA",
    "SRP_RNA",
    "RNase_MRP_RNA",
    "ncRNA",
    "ncRNA_gene",
    "pseudogene",
    "pseudogenic_transcript",
    "cDNA_match",
    "mRNA",
    "transcript",
    "predicted_gene",
    "gene",
    "sequence_feature",
    "biological_region",
    "region",
]

ALIAS = {
    "exon": "exon",
    "noncoding_exon": "noncoding_exon",
    "pseudogenic_exon": "exon",
    "cds": "CDS",
    "five_prime_utr": "five_prime_UTR",
    "five_prime_utr".lower(): "five_prime_UTR",
    "5utr": "five_prime_UTR",
    "5'utr": "five_prime_UTR",
    "three_prime_utr": "three_prime_UTR",
    "3utr": "three_prime_UTR",
    "3'utr": "three_prime_UTR",
    "start_codon": "start_codon",
    "stop_codon": "stop_codon",
    "intron": "intron",
    "gene": "gene",
    "transcript": "transcript",
    "mrna": "mRNA",
    "ncrna_gene": "ncRNA_gene",
    "ncrna": "ncRNA",
    "lnc_rna": "lnc_RNA",
    "lncrna": "lnc_RNA",
    "trna": "tRNA",
    "rrna": "rRNA",
    "snrna": "snRNA",
    "snorna": "snoRNA",
    "pre_mirna": "pre_miRNA",
    "mirna": "pre_miRNA",
    "srp_rna": "SRP_RNA",
    "rnase_mrp_rna": "RNase_MRP_RNA",
    "predicted_gene": "predicted_gene",
    "pseudogene": "pseudogene",
    "pseudogenic_transcript": "pseudogenic_transcript",
    "cdna_match": "cDNA_match",
    "sequence_feature": "sequence_feature",
    "biological_region": "biological_region",
    "region": "region",
    "chromosome": "chromosome",
    "scaffold": "scaffold",
    "supercontig": "supercontig",
}

TID_GTF_RE = re.compile(r'transcript_id\s+"([^"]+)"')
PARENT_GFF_RE = re.compile(r"(?:^|;\s*)Parent=([^;]+)")

# 2026-12-18：gene_biotype / transcript_biotype / GFF3 biotype / RNAcentral type
# 全物种原始注释扫描到的 23 个规范 biotype（大小写统一；miRNA 与 pre_miRNA 分开保留）
BIOTYPES = [
    "protein_coding",
    "nontranslating_CDS",
    "pseudogene",
    "tRNA_pseudogene",
    "transcribed_pseudogene",
    "pre_miRNA",
    "miRNA",
    "lncRNA",
    "sense_intronic",
    "antisense_RNA",
    "tRNA",
    "rRNA",
    "snRNA",
    "snoRNA",
    "SRP_RNA",
    "RNase_MRP_RNA",
    "misc_RNA",
    "ribozyme",
    "scaRNA",
    "precursor_RNA",
    "ncRNA",
    "siRNA",
    "sRNA",
    "autocatalytically_spliced_intron",
    "hammerhead_ribozyme",
    "telomerase_RNA",
    "other",
]
BT_ALIAS = {
    "protein_coding": "protein_coding",
    "nontranslating_cds": "nontranslating_CDS",
    "pseudogene": "pseudogene",
    "trna_pseudogene": "tRNA_pseudogene",
    "transcribed_pseudogene": "transcribed_pseudogene",
    "pre_mirna": "pre_miRNA",
    "mirna": "miRNA",
    "lncrna": "lncRNA",
    "lnc_rna": "lncRNA",
    "sense_intronic": "sense_intronic",
    "antisense_rna": "antisense_RNA",
    "trna": "tRNA",
    "rrna": "rRNA",
    "snrna": "snRNA",
    "snorna": "snoRNA",
    "srp_rna": "SRP_RNA",
    "rnase_mrp_rna": "RNase_MRP_RNA",
    "misc_rna": "misc_RNA",
    "ribozyme": "ribozyme",
    "scarna": "scaRNA",
    "precursor_rna": "precursor_RNA",
    "ncrna": "ncRNA",
    "sirna": "siRNA",
    "srna": "sRNA",
    "autocatalytically_spliced_intron": "autocatalytically_spliced_intron",
    "hammerhead_ribozyme": "hammerhead_ribozyme",
    "telomerase_rna": "telomerase_RNA",
    "other": "other",
}
# 通用结构型值（不是 biotype 分类）跳过
BT_SKIP = {"mrna", "transcript", "cds", "gene", "rnase_p_rna"}
BIOTYPE_PRIORITY = [
    "protein_coding",
    "nontranslating_CDS",
    "pseudogene",
    "tRNA_pseudogene",
    "transcribed_pseudogene",
    "pre_miRNA",
    "miRNA",
    "lncRNA",
    "sense_intronic",
    "antisense_RNA",
    "tRNA",
    "rRNA",
    "snRNA",
    "snoRNA",
    "SRP_RNA",
    "RNase_MRP_RNA",
    "misc_RNA",
    "ribozyme",
    "scaRNA",
    "precursor_RNA",
    "ncRNA",
    "siRNA",
    "sRNA",
    "hammerhead_ribozyme",
    "autocatalytically_spliced_intron",
    "telomerase_RNA",
    "other",
]


def norm_biotype(v):
    if not v:
        return None
    s = v.strip().strip('"').replace(" ", "_")
    if not s or s in (".", "NA", "-") or s.upper().startswith("SO:"):
        return None
    low = s.lower()
    if low in BT_SKIP:
        return None
    if low in BT_ALIAS:
        return BT_ALIAS[low]
    return None


def attr_val(attr: str, key: str):
    m = re.search(r"(?:^|[;\s])" + re.escape(key) + r'\s+"([^"]*)"', attr)
    if m:
        return m.group(1)
    m = re.search(r"(?:^|[;\s])" + re.escape(key) + r"=([^;]+)", attr)
    if m:
        return m.group(1).strip()
    return None


def build_biotype_intervals(row: dict, unknown_bio: set):
    """从原始注释层解析 gene/transcript biotype，union 成 biotype -> chrom -> intervals。"""
    intervals = {b: defaultdict(list) for b in BIOTYPES}
    chrom_fix = (row.get("chrom_fix") or "none").strip()
    xform = strip_version if chrom_fix == "strip_version" else None
    gene_anno = (row.get("gene_anno") or "").strip()
    extras = [p.strip() for p in (row.get("extra_annos") or "").split(";") if p.strip() and p.strip() not in ("NA", "—", "-")]
    layers = [Path(gene_anno)] + [Path(p) for p in extras]
    n_bio_intervals = 0
    for path in layers:
        if not path.exists():
            continue
        # 先判断是否 GTF 风格（有 gene_id " 或 transcript_id "）
        is_gff = None
        with open_maybe_gz(path) as fh:
            for line in fh:
                if not line or line.startswith("#"):
                    continue
                ps = line.rstrip("\n").split("\t")
                if len(ps) < 9:
                    continue
                is_gff = ("=" in ps[8] and 'gene_id "' not in ps[8] and 'transcript_id "' not in ps[8])
                break
        if is_gff is None:
            continue
        gene_bio = {}
        tx_bio = {}
        id2parent = {}
        id2bio = {}
        tx2gene = {}
        if is_gff:
            # pass1：建立 ID -> Parent 与 ID -> biotype
            with open_maybe_gz(path) as fh:
                for line in fh:
                    if not line or line.startswith("#"):
                        continue
                    ps = line.rstrip("\n").split("\t")
                    if len(ps) < 9:
                        continue
                    attr = ps[8]
                    fid = attr_val(attr, "ID")
                    par = attr_val(attr, "Parent")
                    if fid and par:
                        id2parent[fid] = [x.strip() for x in par.split(",") if x.strip()]
                    for k in ("biotype", "gene_biotype", "transcript_biotype", "gene_type", "transcript_type", "type"):
                        b = norm_biotype(attr_val(attr, k))
                        if b:
                            if fid:
                                id2bio.setdefault(fid, b)
                            break
                    tid = attr_val(attr, "transcript_id")
                    gid = attr_val(attr, "gene_id")
                    if tid and gid:
                        tx2gene[tid] = gid
        else:
            # GTF pass1：建立 gene/transcript -> biotype 映射
            with open_maybe_gz(path) as fh:
                for line in fh:
                    if not line or line.startswith("#"):
                        continue
                    ps = line.rstrip("\n").split("\t")
                    if len(ps) < 9:
                        continue
                    attr = ps[8]
                    gid = attr_val(attr, "gene_id")
                    tid = attr_val(attr, "transcript_id")
                    gb = norm_biotype(attr_val(attr, "gene_biotype") or attr_val(attr, "gene_type"))
                    tb = norm_biotype(attr_val(attr, "transcript_biotype") or attr_val(attr, "transcript_type"))
                    if gid:
                        if gb:
                            gene_bio.setdefault(gid, gb)
                        if tid:
                            tx2gene[tid] = gid
                    if tid and tb:
                        tx_bio.setdefault(tid, tb)
        # pass2：每个 feature 区间归到 biotype
        with open_maybe_gz(path) as fh:
            for line in fh:
                if not line or line.startswith("#"):
                    continue
                ps = line.rstrip("\n").split("\t")
                if len(ps) < 9:
                    continue
                attr = ps[8]
                try:
                    s, e = int(ps[3]) - 1, int(ps[4])
                except ValueError:
                    continue
                if e <= s:
                    continue
                chrom = xform(ps[0]) if xform else ps[0]
                bios = set()
                if is_gff:
                    fid = attr_val(attr, "ID")
                    direct = None
                    for k in ("biotype", "gene_biotype", "transcript_biotype", "gene_type", "transcript_type", "type"):
                        direct = norm_biotype(attr_val(attr, k))
                        if direct:
                            break
                    if direct:
                        bios.add(direct)
                    # 向上追溯 Parent 链找 biotype
                    cur = attr_val(attr, "Parent")
                    depth = 0
                    while cur and depth < 4 and not bios:
                        nodes = [x.strip() for x in cur.split(",") if x.strip()]
                        nxt = []
                        for nd in nodes:
                            if nd in id2bio:
                                bios.add(id2bio[nd])
                            nxt.extend(id2parent.get(nd, []))
                        cur = ",".join(nxt) if nxt else None
                        depth += 1
                else:
                    gid = attr_val(attr, "gene_id")
                    tid = attr_val(attr, "transcript_id")
                    for k in ("gene_biotype", "gene_type", "transcript_biotype", "transcript_type", "biotype"):
                        b = norm_biotype(attr_val(attr, k))
                        if b:
                            bios.add(b)
                    if not bios:
                        if tid and tid in tx_bio:
                            bios.add(tx_bio[tid])
                        gm = tx2gene.get(tid) if tid else gid
                        if gm and gm in gene_bio:
                            bios.add(gene_bio[gm])
                        if gid and gid in gene_bio:
                            bios.add(gene_bio[gid])
                if not bios:
                    # 检查是否有未识别的 biotype 值（记录以便发现遗漏）
                    for k in ("biotype", "gene_biotype", "transcript_biotype", "type"):
                        raw = attr_val(attr, k)
                        if raw and not raw.startswith("SO:") and raw.strip() not in (".", "NA"):
                            low = raw.strip().strip('"').lower()
                            if low not in BT_ALIAS and low not in BT_SKIP:
                                unknown_bio.add(raw.strip())
                    continue
                for b in bios:
                    intervals[b][chrom].append((s, e))
                    n_bio_intervals += 1
    merged = {}
    n_merged = 0
    for b in BIOTYPES:
        per_chrom = {}
        for chrom, lst in intervals[b].items():
            lst.sort()
            out = []
            cs, ce = lst[0]
            for s, e in lst[1:]:
                if s <= ce:
                    if e > ce:
                        ce = e
                else:
                    out.append((cs, ce))
                    cs, ce = s, e
            out.append((cs, ce))
            per_chrom[chrom] = out
            n_merged += len(out)
        merged[b] = per_chrom
    print(f"[10] {row['genome_key']}: biotype intervals={n_bio_intervals} merged={n_merged} unknown_biotypes={sorted(unknown_bio)}", flush=True)
    return merged


def norm_feature(ft: str):
    k = ft.strip().lower().replace("-", "_")
    if k in ALIAS:
        return ALIAS[k]
    if k.endswith("_utr") and "five" in k:
        return "five_prime_UTR"
    if k.endswith("_utr") and "three" in k:
        return "three_prime_UTR"
    return None


def clean_tid(x: str) -> str:
    x = x.strip()
    if ":" in x and not x.startswith("ENS"):
        x = x.split(":")[-1]
    return x


def build_feature_intervals(row: dict, unknown: set):
    """读取所有原始注释层，返回 feature -> chrom -> list[(s,e)] 与未知类型集合。"""
    intervals = {f: defaultdict(list) for f in FEATURES}
    exon_by = defaultdict(lambda: defaultdict(list))  # chrom -> tid -> [(s,e)]
    chrom_fix = (row.get("chrom_fix") or "none").strip()
    xform = strip_version if chrom_fix == "strip_version" else None
    gene_anno = (row.get("gene_anno") or "").strip()
    extras = [p.strip() for p in (row.get("extra_annos") or "").split(";") if p.strip() and p.strip() not in ("NA", "—", "-")]
    layers = [Path(gene_anno)] + [Path(p) for p in extras]
    n_lines = 0
    for path in layers:
        if not path.exists():
            print(f"[10] WARN missing annotation layer {path}", file=sys.stderr)
            continue
        with open_maybe_gz(path) as fh:
            for line in fh:
                if not line or line.startswith("#"):
                    continue
                p = line.rstrip("\n").split("\t")
                if len(p) < 9:
                    continue
                n_lines += 1
                chrom = xform(p[0]) if xform else p[0]
                ft_raw = p[2]
                try:
                    s, e = int(p[3]) - 1, int(p[4])
                except ValueError:
                    continue
                if e <= s:
                    continue
                canon = norm_feature(ft_raw)
                if canon is None:
                    unknown.add(ft_raw)
                    continue
                intervals[canon][chrom].append((s, e))
                if canon in ("exon", "noncoding_exon"):
                    attr = p[8]
                    tid = None
                    if 'transcript_id "' in attr:
                        m = TID_GTF_RE.search(attr)
                        if m:
                            tid = clean_tid(m.group(1))
                    if not tid:
                        m = PARENT_GFF_RE.search(attr)
                        if m:
                            tid = clean_tid(m.group(1).split(",")[0])
                    if tid:
                        exon_by[chrom][tid].append((s, e))
    # 由 exon 推导 intron
    n_intron = 0
    for chrom, tdict in exon_by.items():
        for tid, exons in tdict.items():
            if len(exons) < 2:
                continue
            exons.sort()
            merged = []
            cs, ce = exons[0]
            for s, e in exons[1:]:
                if s <= ce:
                    if e > ce:
                        ce = e
                else:
                    merged.append((cs, ce))
                    cs, ce = s, e
            merged.append((cs, ce))
            for i in range(len(merged) - 1):
                a, b = merged[i][1], merged[i + 1][0]
                if b > a:
                    intervals["intron"][chrom].append((a, b))
                    n_intron += 1
    # 合并同类区间（union）
    merged_feats = {}
    n_intervals = 0
    for f in FEATURES:
        per_chrom = {}
        for chrom, lst in intervals[f].items():
            lst.sort()
            out = []
            cs, ce = lst[0]
            for s, e in lst[1:]:
                if s <= ce:
                    if e > ce:
                        ce = e
                else:
                    out.append((cs, ce))
                    cs, ce = s, e
            out.append((cs, ce))
            per_chrom[chrom] = out
            n_intervals += len(out)
        merged_feats[f] = per_chrom
    print(
        f"[10] {row['genome_key']}: layers={len(layers)} lines={n_lines} "
        f"derived_introns={n_intron} merged_intervals={n_intervals} unknown_types={sorted(unknown)}",
        flush=True,
    )
    return merged_feats, unknown


def make_cov(intervals):
    """chrom -> (starts, ends, prefix) 便于 O(log n) 求覆盖长度函数 C(x)。"""
    cov = {}
    for chrom, lst in intervals.items():
        starts = np.asarray([x[0] for x in lst], dtype=np.int64)
        ends = np.asarray([x[1] for x in lst], dtype=np.int64)
        prefix = np.zeros(len(starts) + 1, dtype=np.int64)
        np.cumsum(ends - starts, out=prefix[1:])
        cov[chrom] = (starts, ends, prefix)
    return cov


def cum_cov(x: np.ndarray, starts: np.ndarray, ends: np.ndarray, prefix: np.ndarray) -> np.ndarray:
    """覆盖长度函数 C(x) = [min, x) 内 feature union 的 bp 数。"""
    x = np.asarray(x, dtype=np.int64)
    n = len(starts)
    if n == 0:
        return np.zeros(len(x), dtype=np.int64)
    idx = np.searchsorted(ends, x, side="right")
    c = prefix[idx].astype(np.int64, copy=True)
    mask = idx < n
    if mask.any():
        ii = idx[mask]
        st = starts[ii]
        mm = st < x[mask]
        if mm.any():
            sel = np.flatnonzero(mask)[mm]
            c[sel] += x[sel] - st[mm]
    return c


def process_genome(gkey: str, row: dict):
    t0 = __import__("time").time()
    bed = WORK / "beds" / f"{gkey}.bed"
    ann = OUT / f"{gkey}_annotated.tsv.gz"
    if not bed.exists():
        print(f"[10] skip {gkey}: no bed")
        return
    unknown = set()
    feats, unknown = build_feature_intervals(row, unknown)
    unknown_bio = set()
    bio_feats = build_biotype_intervals(row, unknown_bio)
    covs = {f: make_cov(feats[f]) for f in FEATURES}
    covs_bt = {b: make_cov(bio_feats[b]) for b in BIOTYPES}
    outdir = WORK / "gtf_features"
    outdir.mkdir(parents=True, exist_ok=True)
    feat_path = outdir / f"{gkey}.uid_features.tsv.gz"
    zero_bp_str = "\t".join(["0"] * len(FEATURES))
    zero_bt_str = "\t".join(["0"] * len(BIOTYPES))
    prio_idx = [FEATURES.index(f) for f in PRIORITY]
    prio_bt_idx = [BIOTYPES.index(b) for b in BIOTYPE_PRIORITY]
    uniq_nz = np.zeros(len(FEATURES), dtype=np.int64)
    uniq_bp = np.zeros(len(FEATURES), dtype=np.int64)
    uniq_nz_bt = np.zeros(len(BIOTYPES), dtype=np.int64)
    uniq_bp_bt = np.zeros(len(BIOTYPES), dtype=np.int64)
    n_loci_total = 0

    def emit_chunk(chrom, chunk):
        nonlocal n_loci_total
        nonlocal uniq_nz, uniq_bp, uniq_nz_bt, uniq_bp_bt
        if not chunk:
            return
        uids = [r[0] for r in chunk]
        starts = np.asarray([r[1] for r in chunk], dtype=np.int64)
        ends = np.asarray([r[2] for r in chunk], dtype=np.int64)
        n = len(chunk)
        mat = np.zeros((n, len(FEATURES)), dtype=np.int32)
        for j, f in enumerate(FEATURES):
            cv = covs[f].get(chrom)
            if cv is None:
                continue
            st, en, pre = cv
            bp = cum_cov(ends, st, en, pre) - cum_cov(starts, st, en, pre)
            np.maximum(bp, 0, out=bp)
            mat[:, j] = bp.astype(np.int32)
            uniq_nz[j] += int((bp > 0).sum())
            uniq_bp[j] += int(bp.sum())
        mat_bt = np.zeros((n, len(BIOTYPES)), dtype=np.int32)
        for j, b in enumerate(BIOTYPES):
            cv = covs_bt[b].get(chrom)
            if cv is None:
                continue
            st, en, pre = cv
            bp = cum_cov(ends, st, en, pre) - cum_cov(starts, st, en, pre)
            np.maximum(bp, 0, out=bp)
            mat_bt[:, j] = bp.astype(np.int32)
            uniq_nz_bt[j] += int((bp > 0).sum())
            uniq_bp_bt[j] += int(bp.sum())
        # main class
        main_idx = np.full(n, -1, dtype=np.int16)
        for j in prio_idx:
            m = (main_idx < 0) & (mat[:, j] > 0)
            if m.any():
                main_idx[m] = j
        main_bt_idx = np.full(n, -1, dtype=np.int16)
        for j in prio_bt_idx:
            m = (main_bt_idx < 0) & (mat_bt[:, j] > 0)
            if m.any():
                main_bt_idx[m] = j
        # detail strings
        for i in range(n):
            rowv = mat[i]
            nz = np.flatnonzero(rowv)
            if len(nz) == 0:
                detail = "intergenic"
                main = "intergenic"
            elif len(nz) == 1:
                j = int(nz[0])
                detail = f"{FEATURES[j]}:{int(rowv[j])}"
                main = FEATURES[main_idx[i]] if main_idx[i] >= 0 else "intergenic"
            else:
                pairs = [(FEATURES[int(j)], int(rowv[j])) for j in nz]
                pairs.sort(key=lambda x: (-x[1], x[0]))
                detail = ";".join(f"{f}:{bp}" for f, bp in pairs)
                main = FEATURES[main_idx[i]] if main_idx[i] >= 0 else "intergenic"
            bpflat = "\t".join(map(str, rowv.tolist()))
            rowb = mat_bt[i]
            nzb = np.flatnonzero(rowb)
            if len(nzb) == 0:
                bt_detail = "none"
                bt_main = "none"
            elif len(nzb) == 1:
                j = int(nzb[0])
                bt_detail = f"{BIOTYPES[j]}:{int(rowb[j])}"
                bt_main = BIOTYPES[main_bt_idx[i]] if main_bt_idx[i] >= 0 else "none"
            else:
                pairsb = [(BIOTYPES[int(j)], int(rowb[j])) for j in nzb]
                pairsb.sort(key=lambda x: (-x[1], x[0]))
                bt_detail = ";".join(f"{b}:{bp}" for b, bp in pairsb)
                bt_main = BIOTYPES[main_bt_idx[i]] if main_bt_idx[i] >= 0 else "none"
            btflat = "\t".join(map(str, rowb.tolist()))
            fout.write(f"{uids[i]}\t{bpflat}\t{main}\t{detail}\t{btflat}\t{bt_main}\t{bt_detail}\n")
        n_loci_total += n

    print(f"[10] {gkey}: annotating loci ...", flush=True)
    chrom_fix = (row.get("chrom_fix") or "none").strip()
    xform_bed = strip_version if chrom_fix == "strip_version" else None
    with open(bed) as fb, gzip.open(feat_path, "wt", newline="", compresslevel=3) as fout:
        fout.write("\t".join(
            ["uid"] + [f"GTF_ov_{f}_bp" for f in FEATURES] + ["GTF_feature_main", "GTF_feature_detail"]
            + [f"GTF_ov_bt_{b}_bp" for b in BIOTYPES] + ["GTF_biotype_main", "GTF_biotype_detail"]
        ) + "\n")
        cur_chrom = None
        chunk = []
        for line in fb:
            if not line.strip():
                continue
            p = line.rstrip("\n").split("\t")
            chrom = xform_bed(p[0]) if xform_bed else p[0]
            if chrom != cur_chrom and chunk:
                emit_chunk(cur_chrom, chunk)
                chunk = []
            cur_chrom = chrom
            chunk.append((p[3], int(p[1]), int(p[2])))
            if len(chunk) >= 300000:
                emit_chunk(cur_chrom, chunk)
                chunk = []
        if chunk:
            emit_chunk(cur_chrom, chunk)
    print(f"[10] {gkey}: wrote {feat_path} loci={n_loci_total:,} ({__import__('time').time()-t0:.1f}s)", flush=True)

    # 追加列到旧主表：新流程只写 uid_features，由 06/12 统一合并
    if False and ann.exists():
        print(f"[10] {gkey}: loading uid feature table for join ...", flush=True)
        col_bp = [f"GTF_ov_{f}_bp" for f in FEATURES]
        col_bt = [f"GTF_ov_bt_{b}_bp" for b in BIOTYPES]
        add_cols = col_bp + ["GTF_feature_main", "GTF_feature_detail"] + col_bt + ["GTF_biotype_main", "GTF_biotype_detail"]
        lookup = {}
        with gzip.open(feat_path, "rt") as fh:
            header = fh.readline().rstrip("\n").split("\t")
            off_bt = 1 + len(FEATURES) + 2
            for line in fh:
                p = line.rstrip("\n").split("\t")
                uid = p[0]
                lookup[uid] = (
                    "\t".join(p[1:1 + len(FEATURES)]),
                    p[1 + len(FEATURES)],
                    p[2 + len(FEATURES)],
                    "\t".join(p[off_bt:off_bt + len(BIOTYPES)]),
                    p[off_bt + len(BIOTYPES)],
                    p[off_bt + len(BIOTYPES) + 1],
                )
        tmp = ann.with_suffix(ann.suffix + ".tmp")
        n_rows = n_hit = 0
        with gzip.open(ann, "rt", newline="") as fin, gzip.open(tmp, "wt", newline="", compresslevel=3) as fout:
            reader = csv.reader(fin, delimiter="\t")
            hdr = next(reader)
            add_set = set(add_cols)
            keep_idx = [i for i, c in enumerate(hdr) if c not in add_set]
            base_hdr = [hdr[i] for i in keep_idx]
            w = csv.writer(fout, delimiter="\t", lineterminator="\n")
            w.writerow(base_hdr + add_cols)
            i_uid = hdr.index("uid")
            i_status = hdr.index("status") if "status" in hdr else -1
            for rowv in reader:
                if len(rowv) < len(hdr):
                    rowv += [""] * (len(hdr) - len(rowv))
                base = [rowv[i] if i < len(rowv) else "" for i in keep_idx]
                uid = rowv[i_uid]
                rec = lookup.get(uid)
                status = rowv[i_status] if i_status >= 0 else "ok"
                if rec is not None:
                    bpflat, main, detail, btflat, btmain, btdetail = rec
                    n_hit += 1
                else:
                    bpflat = zero_bp_str
                    main = "organelle" if status == "organelle" else "NA"
                    detail = "NA"
                    btflat = zero_bt_str
                    btmain = "organelle" if status == "organelle" else "NA"
                    btdetail = "NA"
                w.writerow(base + bpflat.split("\t") + [main, detail]
                           + btflat.split("\t") + [btmain, btdetail])
                n_rows += 1
        tmp.replace(ann)
        print(f"[10] {gkey}: joined into annotated rows={n_rows:,} matched={n_hit:,}", flush=True)
        del lookup

    # 写入 unique summary（新流程存 work/gtf_features/summary_d）
    sm_dir = WORK / "gtf_features" / "summary_d"
    sm_dir.mkdir(parents=True, exist_ok=True)
    sm_path = sm_dir / f"{gkey}.tsv"
    with open(sm_path, "w") as fh:
        fh.write("genome_key\tlevel\tfeature\tn_loci\tn_overlap\tfrac\ttotal_bp\n")
        for j, f in enumerate(FEATURES):
            fh.write("\t".join([gkey, "unique", f, str(n_loci_total), str(int(uniq_nz[j])),
                                f"{uniq_nz[j]/max(n_loci_total,1):.6f}", str(int(uniq_bp[j]))]) + "\n")
    bsm_dir = WORK / "gtf_features" / "biotype_summary_d"
    bsm_dir.mkdir(parents=True, exist_ok=True)
    with open(bsm_dir / f"{gkey}.tsv", "w") as fh:
        fh.write("genome_key\tlevel\tbiotype\tn_loci\tn_overlap\tfrac\ttotal_bp\n")
        for j, b in enumerate(BIOTYPES):
            fh.write("\t".join([gkey, "unique", b, str(n_loci_total), str(int(uniq_nz_bt[j])),
                                f"{uniq_nz_bt[j]/max(n_loci_total,1):.6f}", str(int(uniq_bp_bt[j]))]) + "\n")
    print(f"[10] {gkey}: done", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genome-key", nargs="+", default=None)
    args = ap.parse_args()
    refmap = load_reference_map()
    keys = args.genome_key or sorted(p.stem for p in (WORK / "beds").glob("*.bed"))
    for gkey in keys:
        row = refmap.get(gkey)
        if not row:
            print(f"[10] skip unknown {gkey}")
            continue
        process_genome(gkey, row)


if __name__ == "__main__":
    main()
