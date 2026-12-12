#!/usr/bin/env python
"""Convert an ecc_finder ONT map CSV into the unified eccDNA BED contract.

`ont_merge.py` historically wrote 4 columns

    refID  rstart  rend  read_count

and now writes the official ecc_finder 6-column layout

    refID  rstart  rend  read_number  repeat_unit  ecc_len

This script accepts both layouts (and the 7-column black-box variant
`chr start end num_s num_d len [coverage]`) and always emits the unified
BED6+read_count contract (header line included):

    chr  start  end  name  score  strand  read_count

`read_count` is always the circular read number (column 4).  `repeat_unit`
is not used here; `ecc_len` is used only for validation.
"""
import argparse
import sys


BED_HEADER = ["chr", "start", "end", "name", "score", "strand", "read_count"]


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("csv", help="ecc_finder ONT map CSV (ont_merge output)")
    p.add_argument("output", help="Output BED6+read_count file")
    return p.parse_args()


def split_fields(line):
    parts = line.rstrip("\n").split("\t")
    if len(parts) < 4:
        parts = line.rstrip("\n").split(",")
    return parts


def to_int(value):
    try:
        return int(float(value))
    except (TypeError, ValueError):
        return None


def convert(csv_path, output_path):
    written = 0
    skipped = 0
    with open(csv_path) as fin, open(output_path, "w") as fout:
        fout.write("\t".join(BED_HEADER) + "\n")
        for line in fin:
            if not line.strip() or line.startswith("#"):
                continue
            parts = split_fields(line)
            if len(parts) < 4:
                skipped += 1
                continue
            chrom = parts[0]
            start = to_int(parts[1])
            end = to_int(parts[2])
            read_count = to_int(parts[3])
            if start is None or end is None or read_count is None:
                skipped += 1
                continue
            length = to_int(parts[5]) if len(parts) >= 6 else None
            if length is not None and length != end - start:
                sys.stderr.write(
                    "eccfinder_ont_to_bed: length mismatch at {}:{}-{} "
                    "(csv {} vs {})\n".format(chrom, start, end, length, end - start))
            name = "eccDNA_{}_{}_{}".format(chrom, start, end)
            fout.write("{}\t{}\t{}\t{}\t{}\t.\t{}\n".format(
                chrom, start, end, name, read_count, read_count))
            written += 1
    sys.stderr.write(
        "eccfinder_ont_to_bed: wrote {} candidate(s), skipped {} row(s) -> {}\n".format(
            written, skipped, output_path))


if __name__ == "__main__":
    args = parse_args()
    convert(args.csv, args.output)
