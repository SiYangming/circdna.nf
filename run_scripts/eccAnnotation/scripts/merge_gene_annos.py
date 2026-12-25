#!/usr/bin/env python3
"""Merge primary + extra gene/ncRNA GFF/GTF into one HOMER-friendly GTF.

2026-12-17: 改为「转录本级结构保留」合并：
  - 只把 exon / noncoding_exon / pseudogenic_exon 等 exon 等价特征发给 HOMER；
  - 不再把 gene / transcript / mRNA / ncRNA 整体当作 exon 区间（旧版会把 intron 吃掉）；
  - GFF3 通过 ID/Parent 链还原 transcript_id / gene_id（gene -> transcript -> exon）；
  - 没有 exon 子特征的 RNA 特征（tRNA/rRNA/ncRNA/lnc_RNA/...）自身作为单 exon 记录；
  - 多文件合并按 (chrom,start,end,strand,transcript_id) 去重，主注释层优先；
  - 属性写全 gene_id/transcript_id/gene_name/transcript_name/gene_biotype/transcript_biotype。
"""
from __future__ import annotations

import gzip
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lib_anno import open_maybe_gz, strip_version

ATTR_RE = re.compile(r'(\w+)\s+"([^"]*)"|(\w+)=([^;]+)')

EXON_LIKE = {"exon", "noncoding_exon", "pseudogenic_exon"}
RNA_LIKE = {
    "mrna",
    "transcript",
    "ncrna",
    "lnc_rna",
    "lncrna",
    "trna",
    "rrna",
    "snrna",
    "snorna",
    "pre_mirna",
    "mirna",
    "srp_rna",
    "rnase_mrp_rna",
    "pseudogenic_transcript",
    "cdna_match",
}
GENE_LIKE = {"gene", "ncrna_gene", "predicted_gene", "pseudogene"}


def parse_attrs(field: str) -> dict:
    out = {}
    for m in ATTR_RE.finditer(field):
        if m.group(1):
            out[m.group(1)] = m.group(2)
        else:
            out[m.group(3)] = m.group(4).strip().strip('"')
    return out


def attrs_gtf(**kwargs) -> str:
    parts = []
    for k, v in kwargs.items():
        if v is None or v == "":
            continue
        v = str(v).replace('"', "'")
        parts.append(f'{k} "{v}"')
    return "; ".join(parts) + ";"


def _clean_id(x, fallback=None):
    if not x:
        return fallback
    x = str(x).strip()
    if not x:
        return fallback
    if ":" in x and not x.startswith("ENS"):
        x = x.split(":")[-1]
    return x


def _attr_any(a: dict, keys):
    for k in keys:
        v = a.get(k)
        if v and str(v).strip() not in ("", "NA", "."):
            return str(v).strip()
    return ""


def _norm_type(ftype: str) -> str:
    return ftype.strip().lower()


class FileLayer:
    """两遍读取单个 GFF3/GTF 文件，保留 ID->Parent 层级与属性。"""

    def __init__(self, path: Path, chrom_xform=None):
        self.path = path
        self.chrom_xform = chrom_xform
        self.gff = False
        self.id2parent = {}
        self.id2type = {}
        self.id2attrs = {}
        self.tx_of_exon = set()
        self.has_exon_child = set()  # transcript/gene ids that have exon descendants
        self.has_child = set()       # GFF3 ids that have any child record
        self.gtf_exon_tid = set()
        self.gtf_meta_gene = {}
        self.gtf_meta_tx = {}
        self.gtf_tx_exon = set()
        self.gtf_gene_exon = set()
        self.gtf_gene_has_tx = set()
        self._scan()

    def _scan(self):
        with open_maybe_gz(self.path) as fh:
            for line in fh:
                if not line.strip() or line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 9:
                    continue
                ftype, attr = parts[2], parts[8]
                ft = _norm_type(ftype)
                a = parse_attrs(attr)
                # 判断是否 GFF3 风格
                is_gff = ("=" in attr and (' ' not in attr.split("=", 1)[0]))
                if is_gff:
                    self.gff = True
                    fid = a.get("ID")
                    if fid:
                        self.id2type[fid] = ft
                        self.id2attrs[fid] = a
                        par = a.get("Parent")
                        if par:
                            self.id2parent[fid] = [p.strip() for p in par.split(",") if p.strip()]
                    if ft in EXON_LIKE:
                        par = a.get("Parent")
                        if par:
                            for p in par.split(","):
                                p = p.strip()
                                if p:
                                    self.tx_of_exon.add(p)
                    par = a.get("Parent")
                    if par:
                        for p in par.split(","):
                            p = p.strip()
                            if p:
                                self.has_child.add(p)
                else:
                    gid = _clean_id(a.get("gene_id"))
                    tid = _clean_id(a.get("transcript_id")) or gid
                    if gid:
                        st = self.gtf_meta_gene.setdefault(gid, {})
                        for k in ("gene_name", "gene_biotype", "gene_type", "biotype", "gene_source"):
                            if not st.get(k) and a.get(k):
                                st[k] = a[k]
                    if tid:
                        st = self.gtf_meta_tx.setdefault(tid, {})
                        for k in ("transcript_name", "transcript_biotype", "transcript_source"):
                            if not st.get(k) and a.get(k):
                                st[k] = a[k]
                        if not self.gtf_meta_tx[tid].get("biotype") and a.get("biotype"):
                            st["biotype"] = a["biotype"]
                    if ft in EXON_LIKE and tid:
                        self.gtf_tx_exon.add(tid)
                        self.gtf_exon_tid.add(tid)
                        if gid:
                            self.gtf_gene_exon.add(gid)
                    if ft in RNA_LIKE and gid:
                        self.gtf_gene_has_tx.add(gid)

        # 向上传播：exon 的 parent 链上的 transcript / gene 都标记为有 exon
        if self.gff and self.tx_of_exon:
            self.children = {}
            for fid, pars in self.id2parent.items():
                for p in pars:
                    self.children.setdefault(p, []).append(fid)
            # 兼容 exon Parent 直接指向 gene 的 GFF（如 Lycium QHQ1.all.gff）：
            # 若该 gene 有 mRNA/transcript 子特征，则把 exon 归到其子 transcript
            extra_tids = set()
            for p in list(self.tx_of_exon):
                if self.id2type.get(p) in GENE_LIKE:
                    kids = [c for c in self.children.get(p, [])
                            if self.id2type.get(c) in RNA_LIKE]
                    extra_tids.update(kids)
            self.tx_of_exon.update(extra_tids)
            stack = list(self.tx_of_exon)
            seen = set(stack)
            while stack:
                x = stack.pop()
                self.has_exon_child.add(x)
                for p in self.id2parent.get(x, []):
                    if p not in seen:
                        seen.add(p)
                        stack.append(p)

    def has_exon(self, fid: str, tid: str | None = None) -> bool:
        if self.gff:
            return fid in self.has_exon_child
        return (tid or fid) in self.gtf_tx_exon

    def _gene_of_gff(self, tid: str, attrs: dict) -> str:
        # 返回原始 GFF3 ID（不做 _clean_id），保证 id2attrs 查找正确；
        # 输出 GTF 时再统一 _clean_id。
        g = attrs.get("gene") or attrs.get("gene_id")
        if g:
            return str(g).strip()
        cur = tid
        for _ in range(6):
            par = self.id2parent.get(cur)
            if not par:
                break
            p = par[0]
            t = self.id2type.get(p, "")
            if t in GENE_LIKE or t not in (RNA_LIKE | {"cdna_match"}):
                return p
            cur = p
        return tid

    def emit_records(self, out, source_tag: str, seen: set, stats: dict) -> int:
        n = 0
        with open_maybe_gz(self.path) as fh:
            for line in fh:
                if not line.strip() or line.startswith("#"):
                    continue
                parts = line.rstrip("\n").split("\t")
                if len(parts) < 9:
                    continue
                chrom, _src, ftype, start, end, _score, strand, _frame, attr = parts[:9]
                if self.chrom_xform:
                    chrom = self.chrom_xform(chrom)
                try:
                    start_i, end_i = int(start), int(end)
                except ValueError:
                    continue
                if end_i < start_i:
                    continue
                ft = _norm_type(ftype)
                a = parse_attrs(attr)
                emit_from_feature = None
                if ft in EXON_LIKE:
                    emit_from_feature = "exon"
                elif ft in RNA_LIKE:
                    if self.gff:
                        fid = a.get("ID") or ""
                        if not self.has_exon(fid):
                            emit_from_feature = "rna_fallback"
                    else:
                        gid = _clean_id(a.get("gene_id"))
                        tid = _clean_id(a.get("transcript_id")) or gid
                        if tid not in self.gtf_tx_exon:
                            emit_from_feature = "rna_fallback"
                elif ft in GENE_LIKE:
                    if self.gff:
                        fid = a.get("ID") or ""
                        if fid and not self.has_exon(fid) and fid not in self.has_child:
                            # gene 自身无任何 exon/子特征时兜底
                            emit_from_feature = "gene_fallback"
                    else:
                        gid = _clean_id(a.get("gene_id")) or _clean_id(a.get("ID"))
                        if gid and gid not in self.gtf_gene_exon and gid not in self.gtf_gene_has_tx:
                            emit_from_feature = "gene_fallback"

                if not emit_from_feature:
                    continue

                raw_fid = raw_tid = raw_gene = None
                if self.gff:
                    # 内部层级/属性查找必须用原始 GFF3 ID（可能含 gene:/transcript: 等前缀）；
                    # 只在写出 GTF 时做 _clean_id，否则会丢 Parent 链导致 gene_id/属性错位。
                    raw_fid = a.get("ID")
                    fid = _clean_id(raw_fid)
                    parent = a.get("Parent")
                    parents = [p.strip() for p in parent.split(",")] if parent else []
                    if emit_from_feature == "exon":
                        par0 = parents[0] if parents else None
                        if par0 and self.id2type.get(par0) in GENE_LIKE:
                            kids = [c for c in getattr(self, "children", {}).get(par0, [])
                                    if self.id2type.get(c) in RNA_LIKE]
                            raw_tid = kids[0] if kids else par0
                            raw_gene = par0
                        else:
                            raw_tid = par0 if par0 else raw_fid
                            raw_gene = self._gene_of_gff(raw_tid, a) if raw_tid else (a.get("gene") or raw_fid)
                    elif emit_from_feature in ("rna_fallback", "gene_fallback"):
                        if ft in GENE_LIKE:
                            raw_gene = raw_fid or a.get("Name")
                            raw_tid = raw_gene
                        else:
                            raw_tid = raw_fid or (parents[0] if parents else None)
                            raw_gene = self._gene_of_gff(raw_tid, a) if raw_tid else (a.get("gene") or raw_tid)
                    else:
                        raw_tid = parents[0] if parents else a.get("transcript_id")
                        raw_gene = (a.get("gene") or self._gene_of_gff(raw_tid, a)) if raw_tid else None
                    tid = _clean_id(raw_tid)
                    gene = _clean_id(raw_gene)
                else:
                    gene = _clean_id(a.get("gene_id")) or _clean_id(a.get("gene")) or _clean_id(a.get("ID"))
                    tid = _clean_id(a.get("transcript_id")) or gene
                    if ft in GENE_LIKE and not a.get("gene_id"):
                        gene = _clean_id(a.get("gene_id")) or _clean_id(a.get("ID")) or gene
                        tid = gene
                gene = _clean_id(gene) or _clean_id(tid) or "unknown"
                tid = _clean_id(tid) or gene

                # 属性补全（record -> tx/gene meta）
                txm = {}
                gm = {}
                if self.gff:
                    txm = self.id2attrs.get(raw_tid, {}) or {}
                    gm = self.id2attrs.get(raw_gene, {}) or {}
                else:
                    txm = self.gtf_meta_tx.get(tid, {}) or {}
                    gm = self.gtf_meta_gene.get(gene, {}) or {}

                if self.gff:
                    gene_name = (
                        _attr_any(gm, ["gene_name", "Name", "gene"])
                        or _attr_any(a, ["gene_name", "gene", "Name"])
                        or gene
                    )
                    tx_name = (
                        _attr_any(txm, ["transcript_name", "Name", "ID"])
                        or _attr_any(a, ["transcript_name", "Name", "ID"])
                        or tid
                    )
                else:
                    gene_name = (
                        _attr_any(a, ["gene_name", "gene", "Name"])
                        or _attr_any(gm, ["gene_name", "Name", "gene"])
                        or _attr_any(txm, ["gene_name", "gene", "Name"])
                        or gene
                    )
                    tx_name = (
                        _attr_any(a, ["transcript_name", "Name", "ID"])
                        or _attr_any(txm, ["transcript_name", "Name", "ID"])
                        or tid
                    )
                gene_bio = (
                    _attr_any(gm, ["gene_biotype", "gene_type", "biotype", "type"])
                    or _attr_any(a, ["gene_biotype", "gene_type", "biotype", "type"])
                    or _attr_any(txm, ["gene_biotype", "gene_type", "biotype", "type"])
                    or ""
                )
                tx_bio = (
                    _attr_any(txm, ["transcript_biotype", "biotype", "type"])
                    or _attr_any(a, ["transcript_biotype", "biotype", "type"])
                    or ""
                )
                if not tx_bio:
                    if gene_bio:
                        tx_bio = gene_bio
                    else:
                        tt = self.id2type.get(tid, "") if self.gff else ft
                        tx_bio = "protein_coding" if tt in ("mrna", "transcript", "cds", "exon") else (tt or "unknown")
                if not gene_bio:
                    gt = self.id2type.get(gene, "") if self.gff else ""
                    if gt in ("ncrna_gene", "ncrna", "lnc_rna"):
                        gene_bio = gt if gt != "ncrna" else "ncRNA"
                    elif gt in ("predicted_gene", "pseudogene"):
                        gene_bio = tx_bio if tx_bio not in ("exon", "unknown") else gt
                    else:
                        gene_bio = tx_bio

                key = (chrom, start_i, end_i, strand, tid)
                if key in seen:
                    stats["dedup_dropped"] = stats.get("dedup_dropped", 0) + 1
                    continue
                seen.add(key)
                if strand not in ("+", "-"):
                    strand = "."
                line_out = "\t".join(
                    [
                        chrom,
                        source_tag,
                        "exon",
                        str(start_i),
                        str(end_i),
                        ".",
                        strand,
                        ".",
                        attrs_gtf(
                            gene_id=gene,
                            transcript_id=tid,
                            gene_name=gene_name,
                            transcript_name=tx_name,
                            gene_biotype=gene_bio,
                            transcript_biotype=tx_bio,
                        ),
                    ]
                )
                out.write(line_out + "\n")
                n += 1
                stats[ft] = stats.get(ft, 0) + 1
                stats[emit_from_feature] = stats.get(emit_from_feature, 0) + 1
        return n


def merge_annos(paths: list[Path], out_path: Path, chrom_xform=None) -> dict:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    stats = {}
    seen = set()
    with open(out_path, "w") as out:
        out.write("##gtf-version 2.2\n")
        out.write(f"# merged from {len(paths)} annotation files (transcript-level exons)\n")
        for i, p in enumerate(paths):
            tag = p.name.split(".")[0][:40]
            layer = FileLayer(Path(p), chrom_xform=chrom_xform)
            lstats = {"dedup_dropped": 0}
            n = layer.emit_records(out, f"merge{i}_{tag}", seen, lstats)
            stats[str(p)] = n
            print(
                f"[merge] {p.name}: emitted {n} exon records; "
                f"dedup_dropped={lstats.get('dedup_dropped', 0)}; "
                f"rna_fallback={lstats.get('rna_fallback', 0)}; "
                f"gene_fallback={lstats.get('gene_fallback', 0)}",
                flush=True,
            )
    return stats


if __name__ == "__main__":
    import argparse

    ap = argparse.ArgumentParser()
    ap.add_argument("-o", required=True)
    ap.add_argument("inputs", nargs="+")
    ap.add_argument("--strip-version", action="store_true")
    args = ap.parse_args()
    xform = strip_version if args.strip_version else None
    merge_annos([Path(x) for x in args.inputs], Path(args.o), chrom_xform=xform)
