#!/usr/bin/env python3
import argparse
import csv
from pathlib import Path


def nonempty_lines(path):
    with open(path) as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line and not line.startswith("#"):
                yield line


def fasta_ids(path):
    ids = []
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                ids.append(line[1:].split()[0])
    return ids


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--assembly-info", required=True)
    parser.add_argument("--circ-ids", required=True)
    parser.add_argument("--circ-fasta", required=True)
    parser.add_argument("--raw-bed", required=True)
    parser.add_argument("--collapsed-bed", required=True)
    parser.add_argument("--min-mapq", type=int, required=True)
    parser.add_argument("--sample", required=True)
    parser.add_argument("--out", required=True)
    return parser.parse_args()


def main():
    args = parse_args()
    total_contigs = sum(1 for _ in nonempty_lines(args.assembly_info))
    expected_ids = [line.strip() for line in Path(args.circ_ids).read_text().splitlines() if line.strip()]
    observed_ids = fasta_ids(args.circ_fasta)
    if len(expected_ids) != len(set(expected_ids)):
        raise ValueError("Duplicate contig IDs in circ_ids.txt")
    if len(observed_ids) != len(set(observed_ids)) or set(observed_ids) != set(expected_ids):
        raise ValueError("Circular FASTA IDs do not exactly match circ_ids.txt")

    circular_ids = set(expected_ids)
    mapped_ids = set()
    high_mapq_ids = set()
    for line in nonempty_lines(args.raw_bed):
        fields = line.split("\t")
        if len(fields) < 6:
            raise ValueError(f"Malformed BED row: {line}")
        query_id = fields[3]
        if query_id not in circular_ids:
            raise ValueError(f"Non-circular contig found in Flye remapping BED: {query_id}")
        mapped_ids.add(query_id)
        if int(fields[4]) >= args.min_mapq:
            high_mapq_ids.add(query_id)

    collapsed_loci = sum(1 for _ in nonempty_lines(args.collapsed_bed))
    if not expected_ids:
        status = "no_circular_contig"
    elif not mapped_ids:
        status = "no_mapped_circular_contig"
    elif not high_mapq_ids:
        status = "no_high_mapq_alignment"
    else:
        status = "ok"

    row = {
        "sample": args.sample,
        "total_contigs": total_contigs,
        "circular_contigs": len(expected_ids),
        "extracted_contigs": len(observed_ids),
        "mapped_circular_contigs": len(mapped_ids),
        "unmapped_circular_contigs": len(circular_ids - mapped_ids),
        "high_mapq_circular_contigs": len(high_mapq_ids),
        "low_mapq_circular_contigs": len(mapped_ids - high_mapq_ids),
        "collapsed_loci": collapsed_loci,
        "min_mapq": args.min_mapq,
        "status": status,
    }
    with open(args.out, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(row), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerow(row)


if __name__ == "__main__":
    main()
