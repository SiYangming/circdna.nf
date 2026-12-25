#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""Expand multi-segment eccDNA events into one row per segment.

Input : <db>/CircleSeeker/CircleSeeker.tsv.gz  (chrom=multi, start/end=NA, type=Cecc)
        <db>/FLEd/FLEd.tsv.gz                 (chrom=multi, start/end=NA, source_type=MulsegFullJunction)
Output: <db>/dedup_cross_sample/eccDNA_all_engines_multiseg_segments.tsv.gz

Coordinates follow the engine tables (0-based half-open); CircleSeeker `location`
and FLEd `regions` are parsed as-is (verified against CircleSeeker Uecc rows:
location start/end == table start/end).
"""
from __future__ import print_function

import argparse
import gzip
import os
import sys

NA = "NA"


def to_int(text):
    try:
        return int(float(text))
    except (TypeError, ValueError):
        return None


def clean(value):
    text = (value or "").strip()
    if text == "" or text.lower() in ("na", "nan", "none", "."):
        return NA
    return text


def clean_strand(value):
    text = (value or "").strip()
    return text if text in ("+", "-") else "."


def parse_segments(text, sep):
    out = []
    for item in (text or "").split(sep):
        item = item.strip()
        if not item:
            continue
        body = item
        strand = "."
        if body.endswith(")") and "(" in body:
            body, _, tail = body.rpartition("(")
            strand = clean_strand(tail[:-1])
        elif body.count(":") == 2:
            body, _, tail = body.rpartition(":")
            strand = clean_strand(tail)
        chrom, _, span = body.partition(":")
        start_s, _, end_s = span.partition("-")
        start, end = to_int(start_s), to_int(end_s)
        if chrom in ("", NA) or start is None or end is None or end <= start:
            continue
        out.append((chrom, start, end, strand))
    return out


HEADER = [
    "segment_uid", "event_uid", "native_id", "engine", "species", "haplotype",
    "sample", "event_type", "event_class", "n_segments", "seg_order",
    "chrom", "start", "end", "strand", "seg_length",
    "chroms_involved", "event_segments", "related_segment_uids",
    "related_segments", "junction_partner", "junction_type",
    "event_length_bp", "support",
]


def build_events(data_dir):
    events = []
    # CircleSeeker: chrom=multi / start=end=NA / type=Cecc, segments in `location`
    path = os.path.join(data_dir, "CircleSeeker", "CircleSeeker.tsv.gz")
    if not os.path.exists(path):
        path = os.path.join(data_dir, "CircleSeeker.tsv.gz")
    with gzip.open(path, "rt") as fin:
        header = fin.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        for line in fin:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(header):
                continue
            if f[idx["chrom"]] != "multi":
                continue
            if clean(f[idx["start"]]) != NA or clean(f[idx["end"]]) != NA:
                continue
            segments = parse_segments(f[idx["location"]], ";")
            if not segments:
                continue
            sample = clean(f[idx["sample"]])
            native = clean(f[idx["eccDNA_id"]])
            events.append({
                "event_uid": "CircleSeeker|%s|%s" % (sample, native),
                "native_id": native,
                "engine": "CircleSeeker",
                "species": clean(f[idx["species"]]),
                "haplotype": clean(f[idx["haplotype"]]),
                "sample": sample,
                "event_type": clean(f[idx["type"]]),
                "segments": segments,
                "support": clean(f[idx["support"]]),
            })

    # FLEd: chrom=multi / start=end=NA / source_type=MulsegFullJunction, segments in `regions`
    path = os.path.join(data_dir, "FLEd", "FLEd.tsv.gz")
    if not os.path.exists(path):
        path = os.path.join(data_dir, "FLEd.tsv.gz")
    with gzip.open(path, "rt") as fin:
        header = fin.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        for nline, line in enumerate(fin, start=1):
            f = line.rstrip("\n").split("\t")
            if len(f) < len(header):
                continue
            if f[idx["chrom"]] != "multi":
                continue
            if clean(f[idx["start"]]) != NA or clean(f[idx["end"]]) != NA:
                continue
            segments = parse_segments(f[idx["regions"]], "|")
            if not segments:
                continue
            sample = clean(f[idx["sample"]])
            native = "row%d" % nline
            events.append({
                "event_uid": "FLEd|%s|%s" % (sample, native),
                "native_id": native,
                "engine": "FLEd",
                "species": clean(f[idx["species"]]),
                "haplotype": clean(f[idx["haplotype"]]),
                "sample": sample,
                "event_type": clean(f[idx["source_type"]]),
                "segments": segments,
                "support": clean(f[idx["support"]]),
            })
    return events


def write_table(events, out_path):
    rows = []
    n_events = len(events)
    n_segments = 0
    for ev in events:
        segs = ev["segments"]
        n = len(segs)
        n_segments += n
        chroms = sorted({s[0] for s in segs})
        event_class = "multi_segment_same_chr" if len(chroms) == 1 else "multi_segment_inter_chr"
        length_sum = sum(e - s for _, s, e, _ in segs)
        summaries = [
            "s%d:%s:%d-%d(%s)" % (i + 1, c, s, e, st)
            for i, (c, s, e, st) in enumerate(segs)
        ]
        uids = ["%s#seg%d" % (ev["event_uid"], i + 1) for i in range(n)]
        for i, (chrom, start, end, strand) in enumerate(segs):
            related_uids = [u for j, u in enumerate(uids) if j != i]
            related_summaries = [x for j, x in enumerate(summaries) if j != i]
            next_i = (i + 1) % n
            rows.append([
                uids[i], ev["event_uid"], ev["native_id"], ev["engine"],
                ev["species"], ev["haplotype"], ev["sample"],
                ev["event_type"], event_class, str(n), str(i + 1),
                chrom, str(start), str(end), strand, str(end - start),
                ";".join(chroms), ";".join(summaries),
                ";".join(related_uids), ";".join(related_summaries),
                uids[next_i], "adjacent" if next_i == i + 1 else "closing",
                str(length_sum), ev["support"],
            ])

    rows.sort(key=lambda r: (r[4].replace(" ", "_"), r[5], r[11], int(r[12]), int(r[13]),
                             r[3], int(r[10])))
    out_dir = os.path.dirname(out_path)
    if out_dir and not os.path.isdir(out_dir):
        os.makedirs(out_dir)
    with gzip.open(out_path, "wt", compresslevel=6) as fout:
        fout.write("\t".join(HEADER) + "\n")
        for r in rows:
            fout.write("\t".join(r) + "\n")
    return n_events, n_segments


def main():
    here = os.path.dirname(os.path.abspath(__file__))
    env_raw = os.environ.get("ECC_OLD_RAW_DIR") or os.path.expanduser(
        "~/_archive/eccAnnotation_old_20261224/raw_engine_inputs")
    default_db = env_raw if os.path.isdir(env_raw) else os.path.abspath(os.path.join(here, os.pardir))
    ap = argparse.ArgumentParser()
    ap.add_argument("--database-dir", default=default_db)
    ap.add_argument("--out", default="")
    args = ap.parse_args()
    data_dir = os.path.abspath(args.database_dir)
    env_out = os.environ.get("ECC_INPUT_DIR")
    out_path = args.out or (
        os.path.join(env_out, "eccDNA_all_engines_multiseg_segments.tsv.gz") if env_out
        else os.path.join(data_dir, "eccDNA_all_engines_multiseg_segments.tsv.gz"))
    events = build_events(data_dir)
    n_events, n_segments = write_table(events, out_path)
    by_type = {}
    for ev in events:
        by_type[ev["engine"] + ":" + ev["event_type"]] = by_type.get(ev["engine"] + ":" + ev["event_type"], 0) + 1
    print("events=%d segments=%d -> %s" % (n_events, n_segments, out_path), flush=True)
    for key in sorted(by_type):
        print("  %s events=%d" % (key, by_type[key]), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
