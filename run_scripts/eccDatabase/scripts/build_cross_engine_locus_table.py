#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Cross-engine locus table: merge the 8 engine tables into one deduplicated table.

Key: (species, haplotype, chrom, start, end) -- strand is NOT part of the key.
Per locus:
  strand              '+' / '-' only when every supporting record agrees; else '.'
  n_engines, engines  distinct engines (canonical ENGINES order, ';'-joined)
  n_samples, samples  distinct samples (';'-joined, sorted)
  n_samples_plus/minus/unstranded/mixed
                      per-sample strand classification over its records at the locus
  n_records           rows collapsed
  read_type/platform/read_class
                      distinct values mapped from merged/eccDNA_run_tracking.tsv
  engine_n_samples    'Engine:n;...' per-engine distinct sample counts

Row filters and strand normalisation follow build_engine_cross_sample_dedup.py:
skip short rows, find_circ record_type == linear, chrom in (multi, NA, ''),
invalid coordinates (end <= start).  NO_STRAND engines are written as '.'.
"""
from __future__ import print_function

import argparse
import csv
import gzip
import os
import shutil
import subprocess
import sys
import tempfile

ENGINES = ["CIRCexplorer2", "CircleFinder", "find_circ", "CircleSeeker", "FLEd", "Flye", "ecc_finder", "CircleMap"]
NO_STRAND = {"CIRCexplorer2", "CircleFinder", "ecc_finder", "CircleMap"}
ENGINE_TABLE = {e: os.path.join("in", e, e + ".tsv.gz") for e in ENGINES}
REQUIRED = ["species", "sample", "haplotype", "chrom", "start", "end"]
READ_CLASS = {"pe": "short", "clr": "long", "hifi": "long", "ont": "long"}
OUT_HEADER = [
    "species", "haplotype", "chrom", "start", "end", "strand",
    "n_engines", "engines",
    "n_samples", "samples",
    "n_samples_plus", "n_samples_minus", "n_samples_unstranded", "n_samples_mixed",
    "n_records", "read_type", "platform", "read_class", "engine_n_samples",
]
SUMMARY_HEADER = ["scope", "metric", "value"]


def clean_strand(value):
    text = (value or "").strip()
    return text if text in ("+", "-") else "."


def to_int(text):
    try:
        return int(float(text))
    except (TypeError, ValueError):
        return None


def load_tracking(path):
    """sample -> (platform, read_type); first non-empty, non-NA value wins."""
    meta = {}
    with open(path, "rt") as fin:
        for row in csv.DictReader(fin, delimiter="\t"):
            sample = (row.get("sample") or "").strip()
            if not sample:
                continue
            cur_plat, cur_rt = meta.get(sample, ("", ""))
            plat = (row.get("platform") or "").strip()
            rt = (row.get("read_type") or "").strip()
            if not cur_plat and plat not in ("", "NA"):
                cur_plat = plat
            if not cur_rt and rt not in ("", "NA"):
                cur_rt = rt
            meta[sample] = (cur_plat, cur_rt)
    return meta


def write_intermediate(database_dir, tmp_path, tmp_dir):
    stats = {}
    with open(tmp_path, "wt") as fout:
        for engine in ENGINES:
            path = os.path.join(database_dir, ENGINE_TABLE[engine])
            if not os.path.exists(path):
                raise SystemExit("missing engine table: " + path)
            n_in = n_skip = n_kept = 0
            with gzip.open(path, "rt") as fin:
                header = fin.readline().rstrip("\n").split("\t")
                idx = {name: i for i, name in enumerate(header)}
                required = list(REQUIRED)
                if engine not in NO_STRAND:
                    required.append("strand")
                if engine == "find_circ":
                    required.append("record_type")
                missing = [c for c in required if c not in idx]
                if missing:
                    raise SystemExit("%s missing columns: %s" % (path, ",".join(missing)))
                for line in fin:
                    n_in += 1
                    f = line.rstrip("\n").split("\t")
                    if len(f) < len(header):
                        n_skip += 1
                        continue
                    if engine == "find_circ" and f[idx["record_type"]] == "linear":
                        n_skip += 1
                        continue
                    chrom = f[idx["chrom"]]
                    start = to_int(f[idx["start"]])
                    end = to_int(f[idx["end"]])
                    if start is None or end is None or end <= start or chrom in ("multi", "NA", ""):
                        n_skip += 1
                        continue
                    strand = "." if engine in NO_STRAND else clean_strand(f[idx["strand"]])
                    fout.write("\t".join([
                        f[idx["species"]], f[idx["haplotype"]], chrom, str(start), str(end),
                        engine, strand, f[idx["sample"]],
                    ]) + "\n")
                    n_kept += 1
            stats[engine] = {"input_rows": n_in, "skipped_rows": n_skip, "included_rows": n_kept}
            print(engine, "input", n_in, "skipped", n_skip, "included", n_kept, flush=True)

    print("sorting", tmp_path, flush=True)
    sorted_path = tmp_path + ".sorted"
    env = dict(os.environ)
    env["LC_ALL"] = "C"
    with open(sorted_path, "wt") as dst:
        subprocess.check_call([
            "sort", "-t", "\t", "-k1,1", "-k2,2", "-k3,3", "-k4,4n", "-k5,5n",
            "-T", tmp_dir, "-S", "4G", tmp_path,
        ], stdout=dst, env=env)
    return stats, sorted_path


def aggregate(sorted_path, out_path, tracking):
    global_stats = {
        "merged_loci": 0, "loci_n_engines_ge2": 0, "loci_n_samples_ge2": 0,
        "strand_plus": 0, "strand_minus": 0, "strand_unstranded": 0,
    }
    engine_loci = {e: 0 for e in ENGINES}
    engine_samples = {e: set() for e in ENGINES}
    all_samples = set()
    unmapped_samples = set()
    n_engines_dist = {}

    with open(sorted_path, "rt") as fin, gzip.open(out_path, "wt", compresslevel=6) as fout:
        fout.write("\t".join(OUT_HEADER) + "\n")
        cur_key = None
        n_records = 0
        strand_all = set()
        eng_samples = {}
        sample_strands = {}

        def emit():
            if cur_key is None:
                return
            present = [e for e in ENGINES if e in eng_samples]
            samples = sorted(sample_strands)
            plus = minus = unstr = mixed = 0
            for s in samples:
                ss = sample_strands[s]
                if len(ss) == 1:
                    only = next(iter(ss))
                    if only == "+":
                        plus += 1
                    elif only == "-":
                        minus += 1
                    else:
                        unstr += 1
                else:
                    mixed += 1
            if strand_all == {"+"}:
                locus_strand = "+"
            elif strand_all == {"-"}:
                locus_strand = "-"
            else:
                locus_strand = "."
            read_types, platforms, read_classes = set(), set(), set()
            for s in samples:
                if s not in tracking:
                    unmapped_samples.add(s)
                    continue
                plat, rt = tracking[s]
                if plat:
                    platforms.add(plat)
                if rt:
                    read_types.add(rt)
                    rc = READ_CLASS.get(rt)
                    if rc:
                        read_classes.add(rc)
            out = [
                cur_key[0], cur_key[1], cur_key[2], cur_key[3], cur_key[4],
                locus_strand,
                str(len(present)), ";".join(present),
                str(len(samples)), ";".join(samples),
                str(plus), str(minus), str(unstr), str(mixed),
                str(n_records),
                ";".join(sorted(read_types)) or "NA",
                ";".join(sorted(platforms)) or "NA",
                ";".join(sorted(read_classes)) or "NA",
                ";".join("%s:%d" % (e, len(eng_samples[e])) for e in present),
            ]
            fout.write("\t".join(out) + "\n")

            global_stats["merged_loci"] += 1
            if len(present) >= 2:
                global_stats["loci_n_engines_ge2"] += 1
            if len(samples) >= 2:
                global_stats["loci_n_samples_ge2"] += 1
            global_stats["strand_plus" if locus_strand == "+" else
                         "strand_minus" if locus_strand == "-" else "strand_unstranded"] += 1
            n_engines_dist[len(present)] = n_engines_dist.get(len(present), 0) + 1
            for e in present:
                engine_loci[e] += 1

        for line in fin:
            f = line.rstrip("\n").split("\t")
            key = tuple(f[:5])
            if key != cur_key:
                emit()
                cur_key = key
                n_records = 0
                strand_all = set()
                eng_samples = {}
                sample_strands = {}
            engine = f[5]
            strand = f[6]
            sample = f[7]
            n_records += 1
            strand_all.add(strand)
            eng_samples.setdefault(engine, set()).add(sample)
            sample_strands.setdefault(sample, set()).add(strand)
            engine_samples[engine].add(sample)
            all_samples.add(sample)
        emit()

    summary = []
    for engine in ENGINES:
        summary.append([engine, "input_rows", None])
        summary.append([engine, "skipped_rows", None])
        summary.append([engine, "included_rows", None])
        summary.append([engine, "merged_loci_with_engine", engine_loci[engine]])
        summary.append([engine, "samples", len(engine_samples[engine])])
    global_stats["samples"] = len(all_samples)
    global_stats["unmapped_samples"] = len(unmapped_samples)
    return summary, global_stats, sorted(unmapped_samples), n_engines_dist


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    default_db = os.environ.get("ECCDB_ROOT", "/home/siyangming/PlanteccDNADB/eccDatabase")
    ap = argparse.ArgumentParser()
    ap.add_argument("--database-dir", default=default_db)
    ap.add_argument("--out", default="")
    ap.add_argument("--summary", default="")
    ap.add_argument("--tmp-dir", default="")
    ap.add_argument("--tracking", default="")
    args = ap.parse_args()

    db = os.path.abspath(args.database_dir)
    out_path = args.out or os.path.join(db, "out", "dedup_cross_sample", "eccDNA_all_engines_dedup.tsv.gz")
    summary_path = args.summary or os.path.join(db, "out", "dedup_cross_sample", "eccDNA_all_engines_dedup_summary.tsv")
    tracking_path = args.tracking or os.path.join(db, "out", "merged", "eccDNA_run_tracking.tsv")
    if not os.path.exists(tracking_path):
        raise SystemExit("missing tracking file: " + tracking_path)
    tracking = load_tracking(tracking_path)
    print("tracking samples", len(tracking), flush=True)

    cleanup_tmp = False
    tmp_dir = args.tmp_dir
    if not tmp_dir:
        tmp_dir = tempfile.mkdtemp(prefix="cross_engine_loci.")
        cleanup_tmp = True
    elif not os.path.isdir(tmp_dir):
        os.makedirs(tmp_dir)
    tmp_path = os.path.join(tmp_dir, "cross_engine_loci.input.tsv")

    try:
        row_stats, sorted_path = write_intermediate(db, tmp_path, tmp_dir)
        summary_rows, global_stats, unmapped, n_engines_dist = aggregate(sorted_path, out_path, tracking)
        os.unlink(sorted_path)
        if os.path.exists(tmp_path):
            os.unlink(tmp_path)
    finally:
        if cleanup_tmp and os.path.isdir(tmp_dir):
            shutil.rmtree(tmp_dir, ignore_errors=True)

    # fill per-engine row counts into the summary, then append global metrics
    rows = []
    for engine, metric, value in summary_rows:
        if value is None:
            value = row_stats[engine][metric]
        rows.append([engine, metric, value])
    for metric in ["merged_loci", "loci_n_engines_ge2", "loci_n_samples_ge2", "samples",
                   "unmapped_samples", "strand_plus", "strand_minus", "strand_unstranded"]:
        rows.append(["ALL", metric, global_stats[metric]])
    for k in range(1, len(ENGINES) + 1):
        rows.append(["ALL", "n_engines_%d" % k, n_engines_dist.get(k, 0)])

    summary_dir = os.path.dirname(summary_path)
    if summary_dir and not os.path.isdir(summary_dir):
        os.makedirs(summary_dir)
    with open(summary_path, "wt") as fout:
        fout.write("\t".join(SUMMARY_HEADER) + "\n")
        for r in rows:
            fout.write("%s\t%s\t%s\n" % (r[0], r[1], r[2]))

    print("merged loci", global_stats["merged_loci"], "->", out_path, flush=True)
    print("summary ->", summary_path, flush=True)
    if unmapped:
        print("unmapped samples (%d): %s" % (len(unmapped), ";".join(unmapped[:20])), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
