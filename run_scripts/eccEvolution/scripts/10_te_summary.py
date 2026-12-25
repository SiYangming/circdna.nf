#!/usr/bin/env python3
"""05b_te_summary.py -- 汇总 per-locus TE 归类，输出组成与富集。

输入：work/te_intersect/{genome_key}/hits.tsv.gz、bg_hits.tsv.gz
       以及 in/ecc_loci/{genome_key}.bed 的总位点数（用于补 None）
输出：out/te_composition.tsv   genome_key te_class n_loci frac
      out/te_enrichment.tsv    genome_key te_class n_ecc frac_ecc n_bg frac_bg fold p_value p_adj
"""
from __future__ import annotations

import argparse
import gzip
import os
from collections import Counter

import pandas as pd
from scipy.stats import fisher_exact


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

def read_classes(path: str) -> Counter:
    c: Counter = Counter()
    with gzip.open(path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 5:
                c[f[4] if f[4] != "NA" else "Unknown"] += 1
    return c


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=str(_ROOT))
    args = ap.parse_args()
    root = args.root

    comp_rows, enr_rows = [], []
    base = os.path.join(root, "work", "te_intersect")
    for gk in sorted(os.listdir(base)):
        d = os.path.join(base, gk)
        hits = os.path.join(d, "hits.tsv.gz")
        if not os.path.isdir(d) or not os.path.exists(hits):
            continue
        bed = os.path.join(root, "in", "ecc_loci", f"{gk}.bed")
        n_total = sum(1 for _ in open(bed))
        large = os.path.join(d, "large.bed")
        n_large = sum(1 for _ in open(large)) if os.path.exists(large) else 0
        cnt = read_classes(hits)
        cnt["Large_span_excluded"] = n_large
        cnt["None"] = n_total - sum(cnt.values())

        bg_path = os.path.join(d, "bg_hits.tsv.gz")
        bg = read_classes(bg_path) if os.path.exists(bg_path) else Counter()
        n_bg_total = sum(bg.values())

        for cls, n in cnt.most_common():
            comp_rows.append((gk, cls, n, n / n_total))
            if not n_bg_total or cls in ("None", "Large_span_excluded"):
                continue
            nb = bg.get(cls, 0)
            a, b = n, n_total - n
            c, dd = nb, n_bg_total - nb
            _, p = fisher_exact([[a, b], [c, dd]])
            enr_rows.append((gk, cls, n, n / n_total, nb, nb / n_bg_total,
                             (n / n_total) / (nb / n_bg_total) if nb else float("nan"), p))

    pd.DataFrame(comp_rows, columns=["genome_key", "te_class", "n_loci", "frac"]).to_csv(
        os.path.join(_FIG, "te_composition.tsv"), sep="\t", index=False)

    if enr_rows:
        df = pd.DataFrame(enr_rows, columns=["genome_key", "te_class", "n_ecc", "frac_ecc",
                                             "n_bg", "frac_bg", "fold", "p_value"])
        df["p_adj"] = df.groupby("genome_key")["p_value"].transform(
            lambda s: (s * len(s)).clip(upper=1))
        df.to_csv(os.path.join(_FIG, "te_enrichment.tsv"), sep="\t", index=False)

    print(f"[05b] 有 TE 结果的物种数={len({r[0] for r in comp_rows})}")
    print("[05b] out/te_composition.tsv / out/te_enrichment.tsv 已生成")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
