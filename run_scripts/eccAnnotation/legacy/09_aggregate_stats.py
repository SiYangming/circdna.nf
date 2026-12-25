#!/usr/bin/env python3
"""Aggregate eccAnnotation annotated tables into species-level statistics.

Runs on lab65 (or anywhere the out/ directory lives). Streams each
{genome_key}_annotated.tsv.gz once and accumulates two parallel views:

  segment : one count per table row (multi-segment ecc expanded)
  unique  : one count per distinct (chrom, start, end, strand)

Haplotype pairs (Tragopogon hap1/hap2, Amaranthus hap1) are processed in the
same worker so that group-level length quantiles and a random length sample can
be computed on the merged species.

Outputs (small, tab-separated):
  annotation_stats_long.tsv   genome_key, level, dimension, category, n
  species_counts.tsv          one row per genome_key
  group_length_stats.tsv      one row per merged species × level (quantiles)
  group_length_points.tsv     random length sample (<=300 per level per species)
  run.log                     per-group timing / row counts
"""
from __future__ import annotations

import argparse
import gzip
import random
import re
import sys
import time
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

SAMPLE_N = 300

TSS_BINS = [
    ("<=-100k", None, -100_000),
    ("-100k..-10k", -100_000, -10_000),
    ("-10k..-1k", -10_000, -1_000),
    ("-1k..-500", -1_000, -500),
    ("-500..-200", -500, -200),
    ("-200..-50", -200, -50),
    ("-50..0", -50, 0),
    ("0..50", 0, 50),
    ("50..200", 50, 200),
    ("200..500", 200, 500),
    ("500..1k", 500, 1_000),
    ("1k..10k", 1_000, 10_000),
    ("10k..100k", 10_000, 100_000),
    (">100k", 100_000, None),
]

LEN_BINS = [
    ("<100", 0, 100),
    ("100-1k", 100, 1_000),
    ("1k-10k", 1_000, 10_000),
    ("10k-100k", 10_000, 100_000),
    ("100k-1M", 100_000, 1_000_000),
    (">1M", 1_000_000, None),
]

ANNO_CLASSES = {"promoter-TSS", "exon", "intron", "TTS", "Intergenic"}

QUANT_COLS = ("q05", "q25", "med", "q75", "q95")


def tss_bin(value: float) -> str:
    for label, lo, hi in TSS_BINS:
        if lo is None:
            if value <= hi:
                return label
        elif hi is None:
            if value > lo:
                return label
        elif lo < value <= hi:
            return label
    return TSS_BINS[-1][0]


def len_bin(length: int) -> str:
    for label, lo, hi in LEN_BINS:
        if hi is None:
            if length >= lo:
                return label
        elif lo <= length < hi:
            return label
    return LEN_BINS[0][0]


def quantiles(values) -> list[float]:
    """Return p05, p25, p50, p75, p95 (linear interpolation)."""
    if not values:
        return [float("nan")] * 5
    vals = sorted(values)
    n = len(vals)

    def q(p: float) -> float:
        if n == 1:
            return float(vals[0])
        pos = p * (n - 1)
        lo = int(pos)
        hi = min(lo + 1, n - 1)
        frac = pos - lo
        return vals[lo] * (1 - frac) + vals[hi] * frac

    return [q(0.05), q(0.25), q(0.5), q(0.75), q(0.95)]


def process_group(paths: list[Path]) -> dict:
    t0 = time.time()
    ggroup = re.sub(r"_hap[12]$", "", paths[0].name.replace("_annotated.tsv.gz", ""))

    grp_len: dict[str, list[int]] = {"segment": [], "unique": []}
    samples: dict[str, list[int]] = {"segment": [], "unique": []}
    seen_sample: dict[str, int] = {"segment": 0, "unique": 0}

    def add_sample(level: str, value: int):
        seen_sample[level] += 1
        lst = samples[level]
        if len(lst) < SAMPLE_N:
            lst.append(value)
        else:
            j = random.randrange(seen_sample[level])
            if j < SAMPLE_N:
                lst[j] = value

    per_file = []
    for path in paths:
        gkey = path.name.replace("_annotated.tsv.gz", "")
        seg: dict[str, Counter] = {}
        uniq: dict[str, Counter] = {}
        seen: dict[str, int] = {}
        seg_len, uniq_len = [], []
        chroms, engines = set(), set()

        def bump(store: dict[str, Counter], dim: str, cat: str, n: int = 1):
            store.setdefault(dim, Counter())[cat] += n

        raw_rows = 0
        with gzip.open(path, "rt") as fh:
            header = fh.readline().rstrip("\n").split("\t")
            idx = {name: i for i, name in enumerate(header)}
            need = ["chrom", "start", "end", "strand", "status", "Annotation",
                    "Distance to TSS", "Gene Name", "repeat_hit", "n_segments", "engine"]
            missing = [c for c in need if c not in idx]
            if missing:
                raise SystemExit(f"{path.name}: missing columns {missing}")
            ic, is_, ie, ist = idx["chrom"], idx["start"], idx["end"], idx["strand"]
            istat, iann, idist = idx["status"], idx["Annotation"], idx["Distance to TSS"]
            ign, irh, ins, ieng = idx["Gene Name"], idx["repeat_hit"], idx["n_segments"], idx["engine"]
            ifeat = idx.get("GTF_feature_main")
            ibio = idx.get("GTF_biotype_main")

            for line in fh:
                if len(line) <= 1:
                    continue
                raw_rows += 1
                f = line.rstrip("\n").split("\t")
                status = f[istat]
                anno_raw = f[iann]
                anno = anno_raw.split(" (", 1)[0] if anno_raw else ""
                chrom = f[ic]
                chroms.add(chrom)
                start, end = f[is_], f[ie]
                strand = f[ist] or "."
                if strand not in ("+", "-"):
                    strand = "."
                try:
                    nseg = int(f[ins])
                except (TypeError, ValueError):
                    nseg = 1
                nseg_cat = "1" if nseg <= 1 else ("2" if nseg == 2 else ">=3")
                try:
                    length = int(end) - int(start)
                except (TypeError, ValueError):
                    length = 0
                lb = len_bin(length)

                is_organelle = status == "organelle"
                is_pending = (not is_organelle) and anno == ""
                if is_organelle:
                    status_cat = "organelle"
                elif is_pending:
                    status_cat = "pending"
                else:
                    status_cat = "annotated"

                if not is_organelle and anno and anno not in ANNO_CLASSES:
                    anno = "NA"

                # ---------- segment level ----------
                bump(seg, "status_class", status_cat)
                bump(seg, "strand", strand)
                bump(seg, "length_bin", lb)
                bump(seg, "n_segments", nseg_cat)
                if ifeat is not None:
                    bump(seg, "gtf_feature_main", (f[ifeat] if len(f) > ifeat else "") or "NA")
                if ibio is not None:
                    bump(seg, "gtf_biotype_main", (f[ibio] if len(f) > ibio else "") or "NA")
                seg_len.append(length)
                grp_len["segment"].append(length)
                add_sample("segment", length)
                if is_organelle:
                    bump(seg, "anno_class", "Organelle")
                    bump(seg, "length_bin_ok", lb)
                else:
                    hit = f[irh] or "NA"
                    bump(seg, "repeat_hit", hit)
                    bump(seg, "engine", f[ieng])
                    bump(seg, "len_rm", f"{lb}|{hit}")
                    engines.add(f[ieng])
                    if anno:
                        bump(seg, "anno_class", anno)
                        if anno in ANNO_CLASSES:
                            bump(seg, "length_bin_ok", lb)
                        bump(seg, "gene_named", "yes" if f[ign] else "no")
                        try:
                            bump(seg, "tss_bin", tss_bin(float(f[idist])))
                        except (TypeError, ValueError):
                            pass
                    else:
                        bump(seg, "anno_class", "pending")

                # ---------- unique level ----------
                ukey = "\x1f".join((chrom, start, end, strand))
                prev = seen.get(ukey)
                if prev is None:
                    seen[ukey] = nseg
                    uniq_len.append(length)
                    grp_len["unique"].append(length)
                    add_sample("unique", length)
                    bump(uniq, "status_class", status_cat)
                    bump(uniq, "strand", strand)
                    bump(uniq, "length_bin", lb)
                    bump(uniq, "n_segments", nseg_cat)
                    if ifeat is not None:
                        bump(uniq, "gtf_feature_main", (f[ifeat] if len(f) > ifeat else "") or "NA")
                    if ibio is not None:
                        bump(uniq, "gtf_biotype_main", (f[ibio] if len(f) > ibio else "") or "NA")
                    if is_organelle:
                        bump(uniq, "anno_class", "Organelle")
                        bump(uniq, "length_bin_ok", lb)
                    else:
                        hit = f[irh] or "NA"
                        bump(uniq, "repeat_hit", hit)
                        bump(uniq, "len_rm", f"{lb}|{hit}")
                        if anno:
                            bump(uniq, "anno_class", anno)
                            if anno in ANNO_CLASSES:
                                bump(uniq, "length_bin_ok", lb)
                            bump(uniq, "gene_named", "yes" if f[ign] else "no")
                            try:
                                bump(uniq, "tss_bin", tss_bin(float(f[idist])))
                            except (TypeError, ValueError):
                                pass
                        else:
                            bump(uniq, "anno_class", "pending")
                elif nseg > prev:
                    seen[ukey] = nseg
                    old_cat = "1" if prev <= 1 else ("2" if prev == 2 else ">=3")
                    bump(uniq, "n_segments", old_cat, -1)
                    bump(uniq, "n_segments", nseg_cat, 1)

        rows = []
        for level, store in (("segment", seg), ("unique", uniq)):
            for dim, ctr in store.items():
                for cat, n in ctr.items():
                    if n > 0:
                        rows.append((gkey, level, dim, cat, n))

        def total(store, dim):
            return sum(store.get(dim, Counter()).values())

        def get(store, dim, cat):
            return store.get(dim, Counter()).get(cat, 0)

        q_uniq = quantiles(uniq_len)
        q_seg = quantiles(seg_len)
        counts = dict(
            genome_key=gkey,
            n_segment_rows=total(seg, "status_class"),
            n_unique_loci=total(uniq, "status_class"),
            n_annotated_seg=get(seg, "status_class", "annotated"),
            n_pending_seg=get(seg, "status_class", "pending"),
            n_organelle_seg=get(seg, "status_class", "organelle"),
            n_annotated_uniq=get(uniq, "status_class", "annotated"),
            n_pending_uniq=get(uniq, "status_class", "pending"),
            n_organelle_uniq=get(uniq, "status_class", "organelle"),
            n_gene_named_uniq=get(uniq, "gene_named", "yes"),
            n_repeat_hit_uniq=get(uniq, "repeat_hit", "1"),
            n_multiseg_uniq=get(uniq, "n_segments", "2") + get(uniq, "n_segments", ">=3"),
            len_q05_uniq=q_uniq[0], len_q25_uniq=q_uniq[1], len_med_uniq=q_uniq[2],
            len_q75_uniq=q_uniq[3], len_q95_uniq=q_uniq[4],
            len_q05_seg=q_seg[0], len_q25_seg=q_seg[1], len_med_seg=q_seg[2],
            len_q75_seg=q_seg[3], len_q95_seg=q_seg[4],
            n_chroms=len(chroms),
            n_engines=len(engines),
        )
        per_file.append(dict(gkey=gkey, rows=rows, counts=counts, raw_rows=raw_rows,
                             n_unique=len(seen)))

    group_stats = []
    for level in ("unique", "segment"):
        q = quantiles(grp_len[level])
        group_stats.append(dict(genome_group=ggroup, level=level,
                                n=len(grp_len[level]),
                                q05=q[0], q25=q[1], med=q[2], q75=q[3], q95=q[4]))

    points = []
    for level in ("unique", "segment"):
        for v in samples[level]:
            points.append((ggroup, level, v))

    return dict(group=ggroup, files=per_file, group_stats=group_stats,
                points=points, elapsed=time.time() - t0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--anno-dir", default="out", help="directory with *_annotated.tsv.gz")
    ap.add_argument("--out", default="out/anno_stats", help="output directory")
    ap.add_argument("--genome-key", nargs="*", default=None)
    ap.add_argument("--jobs", type=int, default=4)
    args = ap.parse_args()

    anno_dir = Path(args.anno_dir)
    out_dir = Path(args.out)
    out_dir.mkdir(parents=True, exist_ok=True)

    files = sorted(anno_dir.glob("*_annotated.tsv.gz"))
    if args.genome_key:
        wanted = set(args.genome_key)
        files = [f for f in files if f.name.replace("_annotated.tsv.gz", "") in wanted]
    if not files:
        raise SystemExit(f"no annotated tables under {anno_dir}")

    groups: dict[str, list[Path]] = defaultdict(list)
    for f in files:
        gkey = f.name.replace("_annotated.tsv.gz", "")
        groups[re.sub(r"_hap[12]$", "", gkey)].append(f)
    # Oryza last: it dominates the runtime
    order = sorted(groups, key=lambda g: (g.startswith("Oryza_sativa"), g))

    results, logs = [], []
    with ProcessPoolExecutor(max_workers=max(1, args.jobs)) as ex:
        futs = {ex.submit(process_group, groups[g]): g for g in order}
        for fut in as_completed(futs):
            res = fut.result()
            results.append(res)
            rows = sum(f["raw_rows"] for f in res["files"])
            uniq = sum(f["n_unique"] for f in res["files"])
            msg = (f"[agg] {res['group']:<32} keys={len(res['files'])} "
                   f"rows={rows:>10} unique={uniq:>10} {res['elapsed']:7.1f}s")
            print(msg, flush=True)
            logs.append(msg)

    results.sort(key=lambda r: r["group"])

    long_path = out_dir / "annotation_stats_long.tsv"
    tmp = long_path.with_suffix(".tsv.tmp")
    with open(tmp, "w") as fh:
        fh.write("genome_key\tlevel\tdimension\tcategory\tn\n")
        for res in results:
            for f in sorted(res["files"], key=lambda x: x["gkey"]):
                for row in sorted(f["rows"]):
                    fh.write("\t".join(str(x) for x in row) + "\n")
    tmp.replace(long_path)

    count_path = out_dir / "species_counts.tsv"
    cols = list(results[0]["files"][0]["counts"].keys())
    tmp = count_path.with_suffix(".tsv.tmp")
    with open(tmp, "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for res in results:
            for f in sorted(res["files"], key=lambda x: x["gkey"]):
                fh.write("\t".join(str(f["counts"][c]) for c in cols) + "\n")
    tmp.replace(count_path)

    gstats_path = out_dir / "group_length_stats.tsv"
    tmp = gstats_path.with_suffix(".tsv.tmp")
    with open(tmp, "w") as fh:
        fh.write("genome_group\tlevel\tn\tlen_q05\tlen_q25\tlen_med\tlen_q75\tlen_q95\n")
        for res in results:
            for row in res["group_stats"]:
                fh.write(f"{row['genome_group']}\t{row['level']}\t{row['n']}\t"
                         f"{row['q05']}\t{row['q25']}\t{row['med']}\t{row['q75']}\t{row['q95']}\n")
    tmp.replace(gstats_path)

    gpoints_path = out_dir / "group_length_points.tsv"
    tmp = gpoints_path.with_suffix(".tsv.tmp")
    with open(tmp, "w") as fh:
        fh.write("genome_group\tlevel\tlen_bp\n")
        for res in results:
            for g, level, v in res["points"]:
                fh.write(f"{g}\t{level}\t{v}\n")
    tmp.replace(gpoints_path)

    with open(out_dir / "run.log", "w") as fh:
        fh.write("\n".join(logs) + "\n")
    print(f"[agg] wrote {long_path}, {count_path}, {gstats_path}, {gpoints_path}", flush=True)


if __name__ == "__main__":
    sys.exit(main())
