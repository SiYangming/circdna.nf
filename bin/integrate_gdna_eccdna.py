#!/usr/bin/env python3
"""eccDNA / gDNA 联合分析（GDNA_ECCDNA_JOINT 模块调用）。

输入：
  --ecc_bed      eccDNA 位点 BED（chrom, start, end[, ...]；支持 .gz）
  --cnv          gDNA CNV 结果（cnvkit .cns 或 VCF，支持 .gz）
  --sv           gDNA SV 结果（manta / sniffles VCF，支持 .gz）
  --mosdepth     gDNA mosdepth regions.bed（chrom, start, end, depth；支持 .gz）
  --fasta        参考基因组 FASTA（取断点侧翼序列算微同源）
  --prefix       输出前缀
  --flank        SV 断点匹配窗口（默认 50 bp）
  --mh_window    微同源窗口（默认 20 bp）

输出（四张新表，不修改任何上游结果）：
  <prefix>.gdna_background_class.tsv
  <prefix>.sv_breakpoint_match.tsv
  <prefix>.microhomology.tsv
  <prefix>.fold_enrichment.tsv
"""

import argparse
import gzip
import os
import sys
from collections import defaultdict


def opener(path):
    if path.endswith(".gz"):
        return gzip.open(path, "rt")
    return open(path, "rt")


def read_ecc(path):
    out = []
    with opener(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 3:
                continue
            try:
                s, e = int(f[1]), int(f[2])
            except ValueError:
                continue  # header
            out.append((f[0], s, e, "\t".join(f[3:]) if len(f) > 3 else ""))
    return out


def _num(x):
    try:
        return float(x)
    except (ValueError, TypeError):
        return None


def read_cnv(path):
    """返回 {chrom: [(start, end, cn)]}；兼容 cnvkit .cns 与 VCF。"""
    regions = defaultdict(list)
    cn_col = None
    told_header = False
    with opener(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("##"):
                continue
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if not told_header:
                told_header = True
                # VCF header line: CHROM POS ID REF ALT QUAL FILTER INFO
                if f[0] == "CHROM":
                    continue
                # cnvkit .cns header: chromosome start end gene log2 depth p_ttest cn baf
                if f[0].lower() in ("chromosome", "chrom"):
                    header = [x.lower() for x in f]
                    for cand in ("cn", "copy number", "copy", "total_cn"):
                        if cand in header:
                            cn_col = header.index(cand)
                            break
                    continue
            # VCF record（含 <CNV>/<DEL>/<DUP> 或 INFO 带 END=）
            if len(f) >= 8 and ("END=" in f[7] or "<" in f[4] or "SVTYPE" in f[7]):
                chrom, pos, info = f[0], int(f[1]), f[7]
                end = pos
                cn = None
                for kv in info.split(";"):
                    if kv.startswith("END="):
                        end = int(kv[4:])
                    elif kv.startswith("CN="):
                        cn = _num(kv[3:])
                if cn is None and len(f) > 9 and "CN" in f[8].split(":"):
                    idx = f[8].split(":").index("CN")
                    parts = f[9].split(":")
                    cn = _num(parts[idx]) if len(parts) > idx else None
                regions[chrom].append((pos, end, cn))
                continue
            # cnvkit .cns TSV rows
            try:
                chrom = f[0]
                s = int(float(f[1]))
                e = int(float(f[2]))
            except (ValueError, IndexError):
                continue
            cn = None
            if cn_col is not None and len(f) > cn_col:
                cn = _num(f[cn_col])
            if cn is None:
                for token in reversed(f[3:]):
                    v = _num(token)
                    if v is not None and 0 <= v <= 200:
                        cn = v
                        break
            regions[chrom].append((s, e, cn))
    return regions


def read_sv(path):
    svs = []
    with opener(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 8:
                continue
            chrom, pos = f[0], int(f[1])
            info = f[7]
            end = pos
            svtype = "NA"
            for kv in info.split(";"):
                if kv.startswith("END="):
                    end = int(kv[4:])
                elif kv.startswith("SVTYPE="):
                    svtype = kv[7:]
            svs.append((chrom, pos, end, svtype))
    return svs


def read_mosdepth(path):
    depth = defaultdict(list)
    total = 0.0
    n = 0
    with opener(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 4:
                continue
            try:
                s, e, d = int(f[1]), int(f[2]), float(f[3])
            except ValueError:
                continue
            depth[f[0]].append((s, e, d))
            total += d
            n += 1
    bg_mean = total / n if n else 0.0
    return depth, bg_mean


def read_fasta(path):
    seqs = {}
    name = None
    chunks = []
    with opener(path) as fh:
        for line in fh:
            if line.startswith(">"):
                if name:
                    seqs[name] = "".join(chunks).upper()
                name = line[1:].split()[0]
                chunks = []
            else:
                chunks.append(line.strip())
    if name:
        seqs[name] = "".join(chunks).upper()
    return seqs


def microhomology(seqs, chrom, left_bp, right_bp, window=20):
    """断点（0-based left_bp=位点起点前的切口、right_bp=位点终点）的微同源长度与 GC。"""
    seq = seqs.get(chrom)
    if not seq:
        return None, None, None
    lb = max(0, left_bp - window)
    rb = min(len(seq), right_bp + window)
    left = seq[lb:left_bp]
    right = seq[right_bp:rb]
    mh = 0
    for k in range(min(len(left), len(right)), 0, -1):
        if left[-k:] == right[:k]:
            mh = k
            break
    flank = left + right
    gc = (round((flank.count("G") + flank.count("C")) / len(flank), 4) if flank else None)
    return mh, gc, flank


def overlap_len(a_s, a_e, b_s, b_e):
    s = max(a_s, b_s)
    e = min(a_e, b_e)
    return max(0, e - s)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--ecc_bed", required=True)
    ap.add_argument("--cnv", required=True)
    ap.add_argument("--sv", required=True)
    ap.add_argument("--mosdepth", required=True)
    ap.add_argument("--fasta", required=True)
    ap.add_argument("--prefix", required=True)
    ap.add_argument("--flank", type=int, default=50)
    ap.add_argument("--mh_window", type=int, default=20)
    args = ap.parse_args()

    ecc = read_ecc(args.ecc_bed)
    cnv = read_cnv(args.cnv)
    svs = read_sv(args.sv)
    depth, bg_mean = read_mosdepth(args.mosdepth)
    seqs = read_fasta(args.fasta)

    sv_by_chrom = defaultdict(list)
    for c, p, e, t in svs:
        sv_by_chrom[c].append((p, e, t))

    cls_fh = open(f"{args.prefix}.gdna_background_class.tsv", "w")
    sv_fh = open(f"{args.prefix}.sv_breakpoint_match.tsv", "w")
    mh_fh = open(f"{args.prefix}.microhomology.tsv", "w")
    fe_fh = open(f"{args.prefix}.fold_enrichment.tsv", "w")
    for fh in (cls_fh, sv_fh, mh_fh, fe_fh):
        fh.write("#\n")

    cls_fh.write("chrom\tstart\tend\tecc_info\tmax_cn\tmin_cn\tbackground_class\n")
    sv_fh.write("chrom\tecc_start\tecc_end\tsv_pos\tsv_end\tsv_type\tmatch_side\tdistance_bp\n")
    mh_fh.write("chrom\tecc_start\tecc_end\tleft_microhomology_bp\tright_microhomology_bp\tgc_frac\n")
    fe_fh.write("chrom\tstart\tend\tecc_mean_depth\tgdna_bg_mean_depth\tfold_enrichment\tflag\n")

    for chrom, s, e, info in ecc:
        # 1) CNV 背景分类
        max_cn, min_cn = None, None
        for cs, ce, cn in cnv.get(chrom, []):
            if overlap_len(s, e, cs, ce) > 0 and cn is not None:
                max_cn = cn if max_cn is None else max(max_cn, cn)
                min_cn = cn if min_cn is None else min(min_cn, cn)
        if max_cn is None:
            cls = "Episomal_LowCopy"
        elif max_cn >= 4:
            cls = "Amplified_ecDNA"
        elif min_cn is not None and min_cn <= 1:
            cls = "Focal_Deletion_Derived"
        else:
            cls = "Episomal_LowCopy"
        cls_fh.write(f"{chrom}\t{s}\t{e}\t{info}\t{max_cn if max_cn is not None else 'NA'}\t"
                     f"{min_cn if min_cn is not None else 'NA'}\t{cls}\n")

        # 2) SV 断点匹配（±flank）
        for pos, send, svtype in sv_by_chrom.get(chrom, []):
            for side, bp in (("start", s), ("end", e)):
                d = min(abs(bp - pos), abs(bp - send))
                if d <= args.flank:
                    sv_fh.write(f"{chrom}\t{s}\t{e}\t{pos}\t{send}\t{svtype}\t{side}\t{d}\n")

        # 3) 微同源（左断点=s、右断点=e）
        l_mh, _, _ = microhomology(seqs, chrom, s, s, args.mh_window)
        r_mh, _, _ = microhomology(seqs, chrom, e, e, args.mh_window)
        gc_list = []
        for bp in (s, e):
            if seqs.get(chrom):
                lo = max(0, bp - args.mh_window)
                hi = min(len(seqs[chrom]), bp + args.mh_window)
                seg = seqs[chrom][lo:hi]
                if seg:
                    gc_list.append((seg.count("G") + seg.count("C")) / len(seg))
        gc = round(sum(gc_list) / len(gc_list), 4) if gc_list else "NA"
        mh_fh.write(f"{chrom}\t{s}\t{e}\t{l_mh if l_mh is not None else 'NA'}\t"
                    f"{r_mh if r_mh is not None else 'NA'}\t{gc}\n")

        # 4) 深度富集
        tot, n = 0.0, 0
        for ds, de, dd in depth.get(chrom, []):
            ov = overlap_len(s, e, ds, de)
            if ov > 0:
                tot += dd * ov
                n += ov
        ecc_mean = tot / n if n else 0.0
        fold = ecc_mean / bg_mean if bg_mean else 0.0
        flag = "low_or_zero_depth" if ecc_mean == 0 else ("high_fold_repeat_suspect" if fold > 5 else "ok")
        fe_fh.write(f"{chrom}\t{s}\t{e}\t{round(ecc_mean, 3)}\t{round(bg_mean, 3)}\t"
                    f"{round(fold, 3)}\t{flag}\n")

    for fh in (cls_fh, sv_fh, mh_fh, fe_fh):
        fh.close()
    print(f"[integrate_gdna_eccdna] ecc_loci={len(ecc)} sv={len(svs)} cnv_regions={sum(len(v) for v in cnv.values())}",
          file=sys.stderr)


if __name__ == "__main__":
    main()
