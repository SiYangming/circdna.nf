#!/usr/bin/env python3
"""
05_junction_assembly.py — 提取断点两侧 reads 并拼装环化 junction 序列
(需 python3 + pysam, 如 fledtest env)

模型: 真环 concatemer 单元 = [a..b], 连接点 = b|a(下一拷贝头=a)。
  + 链 read 若比对尾部正好落在 b 附近(末碱基≈b)且 3' 有 softclip, 则 clip = a 侧头序列;
  clip 若命中 left_band(a 侧窗口, wrap) -> 支持 b|a 环化; 若命中 right_beyond(越过 b 的基因组)
  -> 说明真实单元右端大于 b(extend, CM 右边界偏小)。
输出: out/junction_assembly/{reads.tsv, summary.tsv, junction.fa}
"""
import os, sys
from collections import Counter
import pysam
import evidence_common as C

FA = "/home/siyangming/PublicDB/reference/Oryza_sativa/Oryza_sativa.IRGSP-1.0.dna.fa"
USE_CE2 = "--ce2" in sys.argv
OUTD = os.path.join(C.OUT, "junction_assembly_ce2" if USE_CE2
                    else "junction_assembly")
MIN_CLIP = 15
KMER = 12
EDGE_L = 260   # 比对末端离 b 多远以内视为“抵到单元尾”

def build_focus():
    """全部 12 个验证位点: 阳性组织两重复 + 1 对照; chr4 保守位点取 L/R 各一"""
    leaf = ["11:20481329-20482596", "2:30787846-30799471", "2:422716-500226",
            "2:6424716-6452955", "4:4476366-4495186", "5:4008875-4018587",
            "6:3702414-3707791", "7:5348762-5436379", "8:7165663-7205521"]
    ctrl = ["4:16367810-16367891", "4:16367811-16367989"]
    out = []
    for rid in leaf:
        out += [(rid, s) for s in ("dt4_L1", "dt4_L2", "ct_L1")]
    out += [("2:211804-212581", s) for s in ("dt4_R1", "dt4_R2", "ct_R1")]
    for rid in ctrl:
        out += [(rid, s) for s in ("dt4_L1", "ct_L1", "dt4_R1")]
    return out


FOCUS = build_focus()


def kmer_index(seq, k=KMER):
    idx = {}
    for i in range(len(seq) - k + 1):
        idx.setdefault(seq[i:i + k], []).append(i)
    return idx


def best_map(query, idx, ref):
    """返回 query 在 ref 上的最佳前缀匹配 (off, run, mm); run<=2 个错配计为匹配内。"""
    q = query.upper()
    cand = Counter()
    for s in range(len(q) - KMER + 1):
        mer = q[s:s + KMER]
        for off in idx.get(mer, []):
            cand[off - s] += 1
    best = (-1, 0, 99)
    for off, cnt in cand.most_common(20):
        if cnt < 2 and len(q) < 30:
            continue
        mm = 0
        run = 0
        maxj = min(len(q), len(ref) - off)
        for j in range(maxj):
            if ref[off + j] != q[j]:
                mm += 1
                if mm > 2:
                    break
            run = j + 1
        if run > best[1] or (run == best[1] and mm < best[2]):
            best = (off, run, mm)
    return best


def main():
    os.makedirs(OUTD, exist_ok=True)
    loci = {r["region_id"]: r for r in C.load_loci()}
    fa = pysam.FastaFile(FA)
    read_rows, sum_rows, seqs_out = [], [], []

    for rid, sample in FOCUS:
        r = loci[rid]
        chrom = r["chrom"]
        bnd = "ce2" if USE_CE2 else "cm"
        if USE_CE2 and r.get("ce2_a"):
            a, b = r["ce2_a"], r["ce2_b"]
        else:
            a, b = r["cm_a"], r["cm_b"]
        a0, b0 = a - 1, b - 1
        bam = pysam.AlignmentFile(C.bam_path(sample), "rb")

        # 参考窗口 (0-based 半开) 及其 1-based 起点
        wins = {
            "left_band":   (a0 - 400, a0 + 600),
            "left_beyond": (max(0, a0 - 1200), a0),
            "right_band":  (b0 - 600, b0 + 400),
            "right_beyond": (b0 + 1, b0 + 1201),
        }
        refstr = {k: fa.fetch(chrom, *v).upper() for k, v in wins.items()}
        ridx = {k: kmer_index(refstr[k]) for k in wins if refstr[k]}
        win1 = {k: v[0] + 1 for k, v in wins.items()}  # window 起点 1-based

        # 抓取比对上两个断点 ±600 的 reads
        def fetch_band(c1):
            c0 = c1 - 1
            out = []
            for rr in bam.fetch(chrom, max(0, c0 - 700), c0 + 700):
                if rr.is_unmapped or rr.is_secondary or rr.is_supplementary:
                    continue
                if rr.reference_start is None or rr.cigartuples is None:
                    continue
                if abs(rr.reference_start - c0) <= 600:
                    out.append(rr)
            return out

        left = fetch_band(a)
        right = fetch_band(b)
        n_left, n_right = len(left), len(right)

        # (1) 配对桥接(仅统计; 两带可能重叠故只报数量级)
        pair_sep, bridged = [], set()
        for rr in left + right:
            if (rr.is_paired and not rr.mate_is_unmapped
                    and rr.next_reference_start is not None):
                key = (rr.query_name, rr.flag)
                # 用 mate 位置判定桥接
                xl = abs(rr.reference_start - a0) <= 600
                xr = abs(rr.reference_start - b0) <= 600
                ml = abs(rr.next_reference_start - a0) <= 600
                mr = abs(rr.next_reference_start - b0) <= 600
                if (xl and mr) or (xr and ml):
                    bridged.add(rr.query_name)
                    pair_sep.append(abs(rr.next_reference_start - rr.reference_start))
        sep_med = sorted(pair_sep)[len(pair_sep) // 2] if pair_sep else None

        # (2) junction softclip reads (+ 链)
        recs = []
        seen = set()
        for rr in left + right:
            key = (rr.query_name, rr.reference_start, rr.flag)
            if key in seen or rr.is_reverse:
                continue
            seen.add(key)
            l5, l3 = 0, 0
            al = []
            for op, n in rr.cigartuples:
                if op == 4:
                    if al:
                        l3 += n
                    else:
                        l5 += n
                elif op in (0, 7, 8):
                    al.append(n)
            if sum(al) < 30:
                continue
            astart1 = rr.reference_start + 1
            aend1 = rr.reference_end
            # 3' clip: 比对末端抵到 b 附近
            if abs(aend1 - b) <= EDGE_L and l3 >= MIN_CLIP:
                clip = rr.query_sequence[-l3:]
                cand = [("left_band", "wrap"), ("right_beyond", "extend")]
                side = "3'"
            # 5' clip: 比对起点在 a 附近 (上一拷贝尾=clip)
            elif abs(astart1 - a) <= EDGE_L and l5 >= MIN_CLIP:
                clip = rr.query_sequence[:l5]
                cand = [("right_band", "wrap"), ("left_beyond", "extend")]
                side = "5'"
            else:
                continue
            best = ("NOMAP", 0, 0, 99, -1)
            for wname, kind in cand:
                if not refstr[wname]:
                    continue
                off, run, mm = best_map(clip, ridx[wname], refstr[wname])
                if run >= MIN_CLIP and run > best[1]:
                    best = (wname, run, mm, kind, off)
            wname, run, mm, kind, off = best
            e1 = s1 = None
            if wname != "NOMAP":
                far1 = win1[wname] + off
                if kind == "wrap" and side == "3'":
                    e1, s1 = aend1, far1
                elif kind == "wrap" and side == "5'":
                    e1, s1 = far1 + run - 1, astart1
            recs.append(dict(qname=rr.query_name, side=side, clip=clip,
                             astart1=astart1, aend1=aend1, target=wname,
                             run=run, mm=mm, far1=None if wname == "NOMAP"
                             else win1[wname] + off, e1=e1, s1=s1))
            read_rows.append([rid, sample, rr.query_name, side, len(clip),
                              astart1, aend1, wname, run, mm,
                              e1 if e1 else "", s1 if s1 else "", clip,
                              "" if wname == "NOMAP" else refstr[wname][off:off + run]])

        # (3) wrap 模态
        wraps = [x for x in recs if x["e1"] is not None]
        E3 = [x["e1"] for x in wraps if x["side"] == "3'"]
        S3 = [x["s1"] for x in wraps if x["side"] == "3'"]
        E5 = [x["e1"] for x in wraps if x["side"] == "5'"]
        S5 = [x["s1"] for x in wraps if x["side"] == "5'"]
        mode = lambda v: Counter(v).most_common(1)[0][0] if v else None
        E_m, S_m = mode(E3), mode(S3)
        E5_m, S5_m = mode(E5), mode(S5)
        s_all = S3 + S5
        s_range = (max(s_all) - min(s_all)) if s_all else None
        sharp = bool(s_all and s_range is not None and s_range <= 20 and len(s_all) >= 5)
        extend_n = sum(1 for x in recs if x["target"] == "right_beyond" or x["target"] == "left_beyond")
        nomap_n = sum(1 for x in recs if x["target"] == "NOMAP")

        # 组装连接序列模型(有模态时给出参考序列; sharp=锐利)
        jseq = model = ""
        if E_m and S_m:
            e1, s1 = E_m, S_m
            # 0-based: 左段 = 1-based [e1-80..e1] -> [e1-81, e1); 右段 = [s1..s1+79] -> [s1-1, s1+79)
            left_part = fa.fetch(chrom, e1 - 81, e1)
            right_part = fa.fetch(chrom, s1 - 1, s1 + 79)
            jseq = left_part + right_part
            tag = "sharp" if sharp else "fuzzy"
            model = (f"{tag} unit_end={e1}(bnd_{bnd}_b={b}) | next_start={s1}(bnd_{bnd}_a={a})  "
                     f"[E-bnd={e1 - b:+d}, S-bnd={s1 - a:+d}]")
            sum_rows.append([rid, sample, n_left, n_right, len(bridged), sep_med,
                             len(wraps), len(E3), len(E5), extend_n, nomap_n,
                             E_m, S_m, E5_m, S5_m, s_range, 1 if sharp else 0,
                             model, jseq])
            seqs_out.append((rid, sample, tag, e1, s1, jseq))
        elif E_m or S_m:
            model = (f"仅单侧模态: 3'E={E_m} S={S_m} 5'E={E5_m} S={S5_m} "
                     f"S_range={s_range} (期望 b={b} a={a})")
            sum_rows.append([rid, sample, n_left, n_right, len(bridged), sep_med,
                             len(wraps), len(E3), len(E5), extend_n, nomap_n,
                             E_m, S_m, E5_m, S5_m, s_range, 0, model, jseq])
        else:
            model = "无 wrap 型 junction read"
            sum_rows.append([rid, sample, n_left, n_right, len(bridged), sep_med,
                             len(wraps), len(E3), len(E5), extend_n, nomap_n,
                             E_m, S_m, E5_m, S5_m, s_range, 0, model, jseq])
        bam.close()
        print(f"[{rid}|{sample}] +reads L/R={len(left)}/{len(right)} "
              f"bridge={len(bridged)} wrap3={len(E3)} wrap5={len(E5)} "
              f"extend={extend_n} nomap={nomap_n} sharp={1 if sharp else 0}",
              flush=True)

    with open(os.path.join(OUTD, "reads.tsv"), "w") as fh:
        fh.write("region_id\tsample\tqname\tside\tclip_len\taligned_start1\t"
                 "aligned_end1\ttarget\trun_matched_bp\tmm\te1_model\ts1_model\t"
                 "clip_seq\tmatched_seq\n")
        for row in read_rows:
            fh.write("\t".join(map(str, row)) + "\n")
    with open(os.path.join(OUTD, "summary.tsv"), "w") as fh:
        fh.write("region_id\tsample\tn_left\tn_right\tn_pair_bridge\tsep_median\t"
                 "n_wrap\twrap3'\twrap5'\tn_extend\tn_nomap\tE_mode3'\tS_mode3'\t"
                 "E_mode5'\tS_mode5'\tS_range\tsharp\tmodel\tjunction_seq\n")
        for row in sum_rows:
            fh.write("\t".join(map(str, row)) + "\n")
    with open(os.path.join(OUTD, "junction_model.fa"), "w") as fh:
        for rid, sample, tag, e1, s1, sq in seqs_out:
            fh.write(f">{rid}|{sample}|{tag}|unit_end={e1}|next_start={s1}\n")
            fh.write(sq + "\n")
    print("[05] done ->", OUTD)


if __name__ == "__main__":
    main()
