#!/usr/bin/env python3
"""15a_prepare_plot_data.py -- 为 ggpubr 三种形式准备下采样绘图数据。"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

COMMON_SRC = ["CIRCexplorer2", "CircleFinder", "find_circ"]
COMMON_ANNO = ["promoter", "TTS", "exon", "Intergenic"]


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

def sample_by(df, keys, n):
    parts = []
    for _, sub in df.groupby(keys, observed=True):
        if len(sub) == 0:
            continue
        parts.append(sub.sample(n=min(len(sub), n), random_state=42))
    return pd.concat(parts, ignore_index=True) if parts else df.iloc[0:0].copy()


def anno_class(s):
    return s.astype(str).str.extract(r"^([A-Za-z_]+)", expand=False).fillna("NA")


def len_bin(s):
    return pd.cut(s.astype(float),
                  bins=[0, 100, 500, 2000, 10000, np.inf],
                  right=False,
                  labels=["<100", "100-500", "500-2k", "2k-10k", ">=10k"]).astype(str)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(_ROOT))
    ap.add_argument("--outdir", default=None)
    ap.add_argument("--score-type", choices=["phylop", "phastcons", "gerp"], default="phylop")
    ap.add_argument("--indir", default=None, help="conservation 结果根目录（默认 _FIG/conservation）")
    args = ap.parse_args()
    root = Path(args.root)
    in_cons = _FIG / "conservation" if not args.indir else Path(args.indir)
    out = _FIG / "conservation" / "ggpubr_three_forms" / "data" if not args.outdir else Path(args.outdir)
    out.mkdir(parents=True, exist_ok=True)

    if args.score_type == "phastcons":
        frac_col, mean_col = "frac_ge_0.8", "mean_phastcons"
        suffix = "_phastcons"
        prefixes = {"Ath": "Ath_allchr_phastCons", "Oryza": "Oryza_allchr_phastCons"}
        sp_keys = ["Ath", "Oryza"]
    elif args.score_type == "gerp":
        frac_col, mean_col = "frac_gt_0", "mean_gerp"
        suffix = "_gerp"
        prefixes = {"Oryza": "Oryza_allchr_gerp"}
        sp_keys = ["Oryza"]
    else:
        frac_col, mean_col = "frac_gt_0", "mean_phylop"
        suffix = ""
        prefixes = {"Ath": "Ath_allchr_phyloP", "Oryza": "Oryza_allchr_phyloP"}
        sp_keys = ["Ath", "Oryza"]
    labels = {"Ath": "A. thaliana", "Oryza": "O. sativa"}
    specs = {
        sp: {
            "obs": in_cons / f"full_{sp}{suffix}" / f"{prefixes[sp]}_locus_scores.tsv.gz",
            "bg": in_cons / f"full_{sp}{suffix}" / f"{prefixes[sp]}_background.tsv.gz",
            "bg_homer": in_cons / f"annotation_matched_{sp}{suffix}" / "bg_homer_annotated.tsv.gz",
            "label": labels[sp],
        } for sp in sp_keys
    }

    overall_parts, source_parts, anno_parts, len_parts = [], [], [], []
    for sp, cfg in specs.items():
        print(f"[15a] {sp} obs ...", flush=True)
        cols = ["source_type", "Annotation", "length", frac_col, mean_col]
        obs = pd.read_csv(cfg["obs"], sep="\t", usecols=cols,
                          dtype={"source_type": str, "Annotation": str})
        print(f"[15a] {sp} bg ...", flush=True)
        bg = pd.read_csv(cfg["bg"], sep="\t", usecols=cols,
                         dtype={"source_type": str, "Annotation": str})
        print(f"[15a] {sp} bg_homer ...", flush=True)
        bgh = pd.read_csv(cfg["bg_homer"], sep="\t",
                          usecols=["anno_class", "length", frac_col, mean_col],
                          dtype={"anno_class": str})

        obs["species"] = cfg["label"]; obs["group"] = "eccDNA"
        bg["species"] = cfg["label"]; bg["group"] = "background"
        bgh["species"] = cfg["label"]; bgh["group"] = "background"

        # overall
        o1 = obs[["species", "group", frac_col, mean_col]]
        b1 = bg[["species", "group", frac_col, mean_col]]
        overall_parts += [sample_by(o1, ["species", "group"], 30000),
                          sample_by(b1, ["species", "group"], 30000)]

        # source (common only)
        o2 = obs[obs["source_type"].isin(COMMON_SRC)][
            ["species", "group", "source_type", frac_col, mean_col]
        ].rename(columns={"source_type": "source"})
        b2 = bg[["species", "group", frac_col, mean_col]].copy()
        b2["source"] = "background"
        source_parts += [sample_by(o2, ["species", "source"], 15000),
                         sample_by(b2, ["species", "source"], 15000)]

        # annotation (observed vs HOMER-annotated background)
        o3 = obs.copy()
        o3["anno_class"] = anno_class(o3["Annotation"])
        o3 = o3[o3["anno_class"].isin(COMMON_ANNO)][
            ["species", "group", "anno_class", frac_col, mean_col]]
        b3 = bgh.copy()
        b3["anno_class"] = b3["anno_class"].replace("NA", np.nan)
        b3 = b3[b3["anno_class"].isin(COMMON_ANNO)][
            ["species", "group", "anno_class", frac_col, mean_col]]
        anno_parts += [sample_by(o3, ["species", "anno_class"], 10000),
                       sample_by(b3, ["species", "anno_class"], 10000)]

        # length (coarse bins)
        o4 = obs.copy(); o4["length_bin"] = len_bin(o4["length"])
        b4 = bg.copy(); b4["length_bin"] = len_bin(b4["length"])
        o4 = o4[["species", "group", "length_bin", frac_col, mean_col]]
        b4 = b4[["species", "group", "length_bin", frac_col, mean_col]]
        len_parts += [sample_by(o4, ["species", "length_bin"], 10000),
                      sample_by(b4, ["species", "length_bin"], 10000)]

    pd.concat(overall_parts, ignore_index=True).to_csv(
        out / "plot_overall.tsv.gz", sep="\t", index=False, compression="gzip")
    pd.concat(source_parts, ignore_index=True).to_csv(
        out / "plot_source.tsv.gz", sep="\t", index=False, compression="gzip")
    pd.concat(anno_parts, ignore_index=True).to_csv(
        out / "plot_annotation.tsv.gz", sep="\t", index=False, compression="gzip")
    pd.concat(len_parts, ignore_index=True).to_csv(
        out / "plot_length.tsv.gz", sep="\t", index=False, compression="gzip")
    for f in ["plot_overall", "plot_source", "plot_annotation", "plot_length"]:
        d = pd.read_csv(out / f"{f}.tsv.gz", sep="\t")
        print(f"[15a] {f}: rows={len(d):,} groups={d['species'].nunique()}x"
              f"{d.groupby('species').size().to_dict()}", flush=True)
    print("[15a] done", flush=True)


if __name__ == "__main__":
    main()
