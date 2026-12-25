"""26_orthogroup_ecc_loci.py -- 生成 orthogroup 关联的 ecc 区域明细表（网站数据库用）

输入：
  out/{genome_key}_evolution.tsv.gz     ecc 位点 + orthogroup 映射
  in/ecc_loci/{genome_key}.tsv      原始 ecc 位点注释（与 evolution 逐行同序）
输出：
  out/orthogroup_ecc_loci.tsv.gz        一行一个 (orthogroup, ecc 位点)
  out/orthogroup_ecc_genes.tsv          一行一个 (orthogroup, genome_key, gene)
"""
from __future__ import annotations

import argparse
import glob
import gzip
import os
import re
from collections import defaultdict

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

PREFIXES = ("mrna:", "transcript:", "rna-", "gene-", "mrna-", "cds-")


def norm_id(x) -> str:
    y = str(x).strip()
    low = y.lower()
    for p in PREFIXES:
        if low.startswith(p):
            y = y[len(p):]
            low = y.lower()
    return y


def base_id(x) -> str:
    y = norm_id(x)
    m = re.match(r"^(.*?)\.\d+$", y)
    return m.group(1) if m else y


EV_COLS = ["genome_key", "uid", "chrom", "start", "end", "strand",
           "conservation_class", "n_species_support", "supporting_species",
           "nearest_gene", "orthogroup", "te_class", "te_family", "subgenome"]
IN_COLS = ["uid", "chrom", "start", "end", "strand", "n_segments", "source_type",
           "Annotation", "Distance_to_TSS", "Gene_Name", "repeat_hit", "anno_status"]

OUT_COLS = ["orthogroup", "genome_key", "uid", "chrom", "start", "end", "length",
            "strand", "n_segments", "source_type", "annotation", "distance_to_tss",
            "nearest_gene", "gene_base_id", "gene_name", "repeat_hit", "anno_status",
            "conservation_class", "n_species_support", "supporting_species",
            "te_class", "te_family", "subgenome"]


def species_order(root: str) -> list[str]:
    res = sorted(glob.glob(os.path.join(root, "work", "orthofinder", "Results_*")))[-1]
    gc = pd.read_csv(os.path.join(res, "Orthogroups", "Orthogroups.GeneCount.tsv"),
                     sep="\t", nrows=1)
    out = []
    for c in gc.columns:
        if c in ("Orthogroup", "Total"):
            continue
        out.append(c[:-4] if c.endswith(".pep") else c)
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(_ROOT))
    ap.add_argument("--chunksize", type=int, default=1_000_000)
    args = ap.parse_args()
    root = args.root
    fig = str(_FIG)
    species = species_order(root)

    loci_path = os.path.join(fig, "orthogroup_ecc_loci.tsv.gz")
    genes_path = os.path.join(fig, "orthogroup_ecc_genes.tsv")

    gene_cnt = {sp: defaultdict(int) for sp in species}
    gene_raw = {}
    gene_name = {}
    total_rows = 0
    total_loci = 0

    with gzip.open(loci_path, "wt", compresslevel=5, newline="") as fh:
        header_written = False
        for sp in species:
            ev_path = os.path.join(fig, f"{sp}_evolution.tsv.gz")
            in_path = os.path.join(root, "in", "ecc_loci", f"{sp}.tsv")
            if not (os.path.exists(ev_path) and os.path.exists(in_path)):
                print(f"[26][WARN] 缺输入 {sp}，跳过")
                continue
            n_sp_rows = 0
            it_ev = pd.read_csv(ev_path, sep="\t", dtype=str, keep_default_na=False,
                                usecols=EV_COLS, chunksize=args.chunksize,
                                compression="infer")
            it_in = pd.read_csv(in_path, sep="\t", dtype=str, keep_default_na=False,
                                usecols=IN_COLS, chunksize=args.chunksize)
            for ev, inp in zip(it_ev, it_in):
                if len(ev) != len(inp):
                    raise SystemExit(f"[26] 行数不一致 {sp}: ev={len(ev)} in={len(inp)}")
                if not (ev["uid"].to_numpy() == inp["uid"].to_numpy()).all():
                    raise SystemExit(f"[26] uid 顺序不一致 {sp}")
                for c in ("chrom", "start", "end", "strand"):
                    if not (ev[c].to_numpy() == inp[c].to_numpy()).all():
                        raise SystemExit(f"[26] {c} 不一致 {sp}")
                og = ev["orthogroup"]
                ng = ev["nearest_gene"]
                mask = (og.ne("NA") & og.ne("")
                        & ng.ne("NA") & ng.ne("") & ng.ne("."))
                if not mask.any():
                    continue
                e = ev.loc[mask]
                i = inp.loc[mask]
                o = pd.DataFrame(index=e.index)
                o["orthogroup"] = e["orthogroup"].to_numpy()
                o["genome_key"] = sp
                o["uid"] = e["uid"].to_numpy()
                o["chrom"] = e["chrom"].to_numpy()
                o["start"] = e["start"].to_numpy()
                o["end"] = e["end"].to_numpy()
                length = (pd.to_numeric(e["end"], errors="coerce")
                          - pd.to_numeric(e["start"], errors="coerce") + 1)
                o["length"] = length.fillna(-1).astype(int).to_numpy()
                o["strand"] = e["strand"].to_numpy()
                o["n_segments"] = i["n_segments"].to_numpy()
                o["source_type"] = i["source_type"].to_numpy()
                o["annotation"] = i["Annotation"].to_numpy()
                o["distance_to_tss"] = i["Distance_to_TSS"].to_numpy()
                o["nearest_gene"] = e["nearest_gene"].to_numpy()
                o["gene_base_id"] = e["nearest_gene"].map(base_id).to_numpy()
                o["gene_name"] = i["Gene_Name"].to_numpy()
                o["repeat_hit"] = i["repeat_hit"].to_numpy()
                o["anno_status"] = i["anno_status"].to_numpy()
                o["conservation_class"] = e["conservation_class"].to_numpy()
                o["n_species_support"] = e["n_species_support"].to_numpy()
                o["supporting_species"] = e["supporting_species"].to_numpy()
                o["te_class"] = e["te_class"].to_numpy()
                o["te_family"] = e["te_family"].to_numpy()
                o["subgenome"] = e["subgenome"].to_numpy()

                o.to_csv(fh, sep="\t", index=False, header=not header_written)
                header_written = True
                n_sp_rows += len(o)

                gdf = o[["orthogroup", "gene_base_id", "nearest_gene", "gene_name"]]
                cnt = gdf.groupby(["orthogroup", "gene_base_id"], sort=False).size()
                for (og_id, gb), n in cnt.items():
                    gene_cnt[sp][(og_id, gb)] += int(n)
                first = gdf.groupby(["orthogroup", "gene_base_id"], sort=False)["nearest_gene"].first()
                for (og_id, gb), raw in first.items():
                    gene_raw.setdefault((sp, og_id, gb), raw)
                named = gdf[~gdf["gene_name"].isin(["NA", "", "."])]
                nm = named.groupby(["orthogroup", "gene_base_id"], sort=False)["gene_name"].first()
                for (og_id, gb), name in nm.items():
                    grep = (sp, og_id, gb)
                    if not gene_name.get(grep):
                        gene_name[grep] = name
            total_loci += n_sp_rows
            print(f"[26] {sp:<28} 输出 {n_sp_rows} 行（orthogroup != NA 的 ecc 位点）")

    total_rows = total_loci
    gene_rows = []
    for sp in species:
        for (og_id, gb), n in gene_cnt[sp].items():
            grep = (sp, og_id, gb)
            gene_rows.append({
                "orthogroup": og_id,
                "genome_key": sp,
                "gene_base_id": gb,
                "gene_id": gene_raw.get(grep, gb),
                "gene_name": gene_name.get(grep, ""),
                "n_ecc_loci": n,
            })
    genes = pd.DataFrame(gene_rows, columns=[
        "orthogroup", "genome_key", "gene_base_id", "gene_id", "gene_name", "n_ecc_loci"])
    genes = genes.sort_values(["orthogroup", "genome_key", "gene_base_id"], kind="mergesort")
    genes.to_csv(genes_path, sep="\t", index=False)

    print(f"[26] 输出 {loci_path}: {total_rows} 个 ecc 位点 × {len(OUT_COLS)} 列")
    print(f"[26] 输出 {genes_path}: {len(genes)} 条 (orthogroup, 物种, 基因) × {genes.shape[1]} 列")
    print(f"[26] 校验：位点数={total_loci}，基因-位点合计={int(genes['n_ecc_loci'].sum())}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
