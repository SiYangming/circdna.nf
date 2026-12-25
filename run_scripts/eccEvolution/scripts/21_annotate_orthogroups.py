#!/usr/bin/env python3
"""13_annotate_orthogroups.py -- 给 356 个显著富集 orthogroup 做功能注释

数据源：只用 PublicDB 已有的基因组注释（work/anno/{genome_key}.*），不再下载新数据。
  - GTF（Arabidopsis/Oryza/Triticum/Beta/Daucus/Helianthus/Solanum）：gene_name 作为 symbol
  - GFF3（Alopecurus/Artemisia/Cynodon/Nicotiana/Cryptomeria/...）：Name 作为 symbol，
    Note/product 作为 description（过滤 uncharacterized/hypothetical）
输出：
  out/orthogroup_enriched_annotation.tsv
"""
from __future__ import annotations

import argparse
import glob
import gzip
import os
import re
from collections import defaultdict, Counter

import pandas as pd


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

def open_any(path: str):
    return gzip.open(path, "rt") if path.endswith(".gz") else open(path)

PREFIXES = ("mrna:", "transcript:", "rna-", "gene-", "mrna-", "cds-")
BAD_DESC = re.compile(r"^(uncharacterized|hypothetical|predicted protein|putative uncharacterized|"
                      r"protein of unknown function|none|NA|nan)$", re.I)
BAD_SYM = re.compile(r"^(XM_|XR_|NM_|NR_|NC_|NW_|AC_|ENS[A-Z]*\d|TraesCS|LOC\d|rna-|gene-|mRNA-|"
                     r"g\d+\.|Lr\d{2}[mg]\d+|Os\d{2}t\d{5})", re.I)

PRIORITY = [
    "Arabidopsis_thaliana", "Oryza_sativa", "Solanum_lycopersicum",
    "Triticum_aestivum", "Beta_vulgaris", "Daucus_carota", "Nicotiana_benthamiana",
    "Lycium_ruthenicum", "Helianthus_annuus", "Artemisia_annua", "Cynodon_dactylon",
    "Cryptomeria_japonica", "Alopecurus_myosuroides",
]


def norm(x: str) -> str:
    y = str(x).strip()
    low = y.lower()
    for p in PREFIXES:
        if low.startswith(p):
            y = y[len(p):]
            low = y.lower()
    return y


def base_id(x: str) -> str:
    y = norm(x)
    m = re.match(r"^(.*?)\.\d+$", y)
    return m.group(1) if m else y


def parse_gtf(path: str):
    """gene_id/transcript_id -> symbol, description"""
    sym, desc = {}, {}
    rx = lambda pat: re.compile(pat)
    r_id = rx(r'gene_id "([^"]+)"')
    r_tid = rx(r'transcript_id "([^"]+)"')
    r_gn = rx(r'gene_name "([^"]+)"')
    r_dn = rx(r'description "([^"]+)"')
    with open_any(path) as fh:
        for line in fh:
            if line.startswith("#") or "\t" not in line:
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            a = f[8]
            mid = r_id.search(a)
            mtid = r_tid.search(a)
            mgn = r_gn.search(a)
            mdn = r_dn.search(a)
            symval = mgn.group(1) if mgn else None
            descval = mdn.group(1) if mdn else None
            if mid:
                gid = mid.group(1)
                if symval and symval != gid and not BAD_SYM.match(symval):
                    sym.setdefault(gid, symval)
                if descval and not BAD_DESC.match(descval.strip()):
                    desc.setdefault(gid, descval)
            if mtid:
                tid = mtid.group(1)
                if symval:
                    sym.setdefault(tid, symval)
                if descval and not BAD_DESC.match(descval.strip()):
                    desc.setdefault(tid, descval)
    return sym, desc


def gff_attrs(a: str):
    d = {}
    for part in a.split(";"):
        if "=" in part:
            k, v = part.split("=", 1)
            d[k.strip()] = v.strip()
    return d


def parse_gff(path: str):
    """ID / Parent -> symbol, description；转录本继承 gene 的 Name/Note"""
    sym, desc = {}, {}
    gene_rec = {}
    tx_parent = {}
    with open_any(path) as fh:
        for line in fh:
            if line.startswith("#") or "\t" not in line:
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            attrs = gff_attrs(f[8])
            t = f[2].lower()
            if t not in ("gene", "mrna", "transcript", "rna"):
                continue
            gid = attrs.get("ID", "")
            name = attrs.get("Name", "")
            note = attrs.get("Note") or attrs.get("product") or attrs.get("description") or ""
            if t == "gene":
                if name and name != gid and not BAD_SYM.match(name):
                    sym.setdefault(gid, name)
                if note and not BAD_DESC.match(note.strip()):
                    desc.setdefault(gid, note.strip())
                gene_rec[gid] = (name, note)
            else:
                if gid:
                    tx_parent[gid] = attrs.get("Parent", "")
                    if name and name != gid and not BAD_SYM.match(name):
                        sym.setdefault(gid, name)
                    if note and not BAD_DESC.match(note.strip()):
                        desc.setdefault(gid, note.strip())
    # 转录本继承 gene 的名字/描述
    for tid, parent in tx_parent.items():
        p = parent.split(",")[0]
        if p in gene_rec:
            name, note = gene_rec[p]
            if tid not in sym and name and name != p:
                sym[tid] = name
            if tid not in desc and note and not BAD_DESC.match(note.strip()):
                desc[tid] = note.strip()
    return sym, desc


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(_ROOT))
    args = ap.parse_args()
    root = args.root
    outdir = str(_FIG)

    og_path = sorted(glob.glob(os.path.join(root, "work", "orthofinder", "Results_*",
                                            "Orthogroups", "Orthogroups.tsv")))[-1]
    og = pd.read_csv(og_path, sep="\t")
    rec = pd.read_csv(os.path.join(outdir, "orthogroup_ecc_recurrence.tsv"), sep="\t")
    rec["has_ecc_gene"] = rec["has_ecc_gene"].astype(str).isin(["True", "TRUE", "true"])
    enriched = rec[(rec["has_ecc_gene"]) & (rec["p_adj"] < 0.05) & (rec["odds_ratio"] > 1)].copy()
    enriched_ids = set(enriched["orthogroup"])
    print(f"[13] 富集 OG: {len(enriched_ids)}")

    anno_files = {}
    for f in glob.glob(os.path.join(root, "work", "anno", "*")):
        key = os.path.basename(f).rsplit(".", 1)[0]
        anno_files[key] = f

    sym_maps, desc_maps = {}, {}
    for key, f in anno_files.items():
        if f.endswith(".gtf"):
            s, d = parse_gtf(f)
        else:
            s, d = parse_gff(f)
        sym_maps[key], desc_maps[key] = s, d
        print(f"[13] 注释解析 {key:<28} sym={len(s):>7} desc={len(d):>7}")

    # OG 列名去掉 .pep
    sp_cols = {}
    for c in og.columns:
        if c == "Orthogroup":
            continue
        sp_cols[c[:-4] if c.endswith(".pep") else c] = c

    def lookup_sym(key, gid, cache):
        if gid in cache:
            return cache[gid]
        m = sym_maps.get(key, {})
        out = m.get(gid) or m.get(norm(gid)) or m.get(base_id(gid))
        cache[gid] = out
        return out

    def lookup_desc(key, gid, cache):
        if gid in cache:
            return cache[gid]
        m = desc_maps.get(key, {})
        out = m.get(gid) or m.get(norm(gid)) or m.get(base_id(gid))
        cache[gid] = out
        return out

    rows = []
    og_sub = og[og["Orthogroup"].isin(enriched_ids)]
    sym_cache, desc_cache = {}, {}
    for _, r in og_sub.iterrows():
        ogid = r["Orthogroup"]
        per_sp = {}
        for key, col in sp_cols.items():
            cell = r[col]
            if not isinstance(cell, str) or not cell.strip():
                continue
            genes = [g.strip() for g in cell.split(",") if g.strip()]
            per_sp[key] = genes
        # 代表 symbol：按 PRIORITY 找第一个有 symbol 的物种，取该物种内最常见 symbol
        rep_sym, rep_sp = "", ""
        for sp in PRIORITY + sorted(per_sp):
            if sp not in per_sp:
                continue
            vals = [lookup_sym(sp, g, sym_cache) for g in per_sp[sp]]
            vals = [v for v in vals if v]
            if vals:
                rep_sym = Counter(vals).most_common(1)[0][0]
                rep_sp = sp
                break
        rep_desc, rep_desc_sp = "", ""
        for sp in PRIORITY + sorted(per_sp):
            if sp not in per_sp:
                continue
            vals = [lookup_desc(sp, g, desc_cache) for g in per_sp[sp]]
            vals = [v for v in vals if v]
            if vals:
                rep_desc = Counter(vals).most_common(1)[0][0]
                rep_desc_sp = sp
                break
        # 示例成员（带 symbol 的）
        examples = []
        for sp in list(per_sp)[:]:
            for g in per_sp[sp][:2]:
                s = lookup_sym(sp, g, sym_cache)
                if s:
                    examples.append(f"{sp}:{g}({s})")
                if len(examples) >= 4:
                    break
            if len(examples) >= 4:
                break
        n_members = sum(len(v) for v in per_sp.values())
        n_annot = sum(1 for sp, gs in per_sp.items()
                      for g in gs if lookup_sym(sp, g, sym_cache))
        rows.append({
            "orthogroup": ogid,
            "gene_symbol": rep_sym,
            "description": rep_desc,
            "annot_species": rep_sp,
            "desc_species": rep_desc_sp,
            "n_annot_members": n_annot,
            "n_members": n_members,
            "n_species_in_table": len(per_sp),
            "example_members": "; ".join(examples[:4]),
        })

    ann = pd.DataFrame(rows)
    merged = enriched.merge(ann, on="orthogroup", how="left")
    merged["frac_ecc_genes"] = merged["n_ecc_genes"] / merged["n_genes_in_og"]
    merged = merged.sort_values(["p_adj", "odds_ratio"], ascending=[True, False])
    merged.to_csv(os.path.join(outdir, "orthogroup_enriched_annotation.tsv"), sep="\t",
                  index=False)
    n_sym = (merged["gene_symbol"].fillna("") != "").sum()
    n_desc = (merged["description"].fillna("") != "").sum()
    print(f"[13] 输出 {len(merged)} 个 OG；有 symbol {n_sym}，有描述 {n_desc}")
    print(merged[["orthogroup", "gene_symbol", "n_ecc_genes", "n_genes_in_og",
                  "odds_ratio"]].head(15).to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
