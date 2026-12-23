#!/usr/bin/env python3
"""ont_merge.py - Merge Genrich enrichment sites with unit-read alignments (ONT map).

Slim re-implementation of ecc_finder's map-ont.py merge step
(bedtools intersect -wao -> per-site read counting).  Writes the official
ecc_finder output layout:

    {prefix}.csv    header-less, tab-separated, 6 columns
                    refID  rstart  rend  read_number  repeat_unit  ecc_len
    {prefix}.fasta  headers ``>{refID}:{rstart}-{rend}`` (same as ``seqtk subseq``)

Column semantics
----------------
read_number : distinct circular reads supporting the locus (>= min_bound of the
              locus covered); loci with <= 2 reads are dropped, exactly as in
              the previous 4-column releases.
repeat_unit : number of PAF alignments overlapping the locus (any overlap),
              i.e. the total repeat-unit alignments.  ecc_finder's original
              script sums per-read tandem alignments after keeping reads with
              > 1 alignment; this build reports all overlapping alignments so
              that the locus set stays identical to the 4-column releases.
              This is also the value the legacy 4-column CSV carried in
              column 4, so ``repeat_unit`` reproduces the historical counts.
ecc_len     : eccDNA sequence length (``rend - rstart``).

The 4-column legacy layout (refID, rstart, rend, read_count) is still accepted
for backward compatibility.
"""
import argparse
import os
import subprocess
import sys

from pybedtools import BedTool


def log(msg):
    sys.stderr.write(f"[ont_merge] {msg}\n")
    sys.stderr.flush()


def write_empty(prefix):
    open(f"{prefix}.csv", "w").close()
    open(f"{prefix}.fasta", "w").close()


def main():
    parser = argparse.ArgumentParser(description="Merge Genrich sites with unit-read PAF alignments")
    parser.add_argument("--site", required=True, help="Genrich enrichment sites BED (chr,start,end)")
    parser.add_argument("--paf-bed", required=True,
                        help="filtered PAF BED (refID,rstart,rend,queryID,qlen,direction)")
    parser.add_argument("--ref", required=True, help="Reference genome FASTA")
    parser.add_argument("--prefix", default="ecc.ont", help="Output prefix [ecc.ont]")
    parser.add_argument("--min-bound", type=float, default=0.8,
                        help="Boundary coverage fraction [0.8]")
    args = parser.parse_args()

    site = BedTool(args.site)
    paf = BedTool(args.paf_bed)
    inter = site.intersect(paf, wao=True, f=args.min_bound, nonamecheck=True)
    if inter.count() == 0:
        log("No site overlaps found; writing empty outputs.")
        write_empty(args.prefix)
        sys.exit(0)

    df = inter.to_dataframe(
        names=["chrom", "start", "end", "p_chrom", "p_start", "p_end",
               "p_name", "p_qlen", "p_dir", "overlap"]
    )
    # unify chromosome dtype so numeric names (e.g. "1".."5") and named chromosomes
    # (Mt/Pt) are grouped under the same string key instead of splitting duplicate groups
    df["chrom"] = df["chrom"].astype(str)
    df["p_chrom"] = df["p_chrom"].astype(str)
    g = df.groupby(["chrom", "start", "end"]).agg(
        read_number=("p_name", "nunique"),
    ).reset_index()
    g = g[g["read_number"] > 2].reset_index(drop=True)

    if g.empty:
        log("No sites passed the read-count filter; writing empty outputs.")
        write_empty(args.prefix)
        sys.exit(0)

    g = g.sort_values(["chrom", "start", "end"], kind="mergesort").reset_index(drop=True)

    # repeat_unit: every PAF alignment overlapping the locus (no boundary fraction),
    # matching the legacy 4-column read_count and ecc_finder's repeat-unit total.
    sites_bed = f"{args.prefix}.tmp.bed"
    g[["chrom", "start", "end"]].to_csv(sites_bed, sep="\t", header=False, index=False)
    cov = BedTool(sites_bed).coverage(paf, counts=True, nonamecheck=True)
    cov_df = cov.to_dataframe(names=["chrom", "start", "end", "repeat_unit"])
    # keep the join keys dtype-consistent for numeric-only chromosome names (e.g. Arabidopsis)
    g["chrom"] = g["chrom"].astype(str)
    cov_df["chrom"] = cov_df["chrom"].astype(str)
    g = g.merge(cov_df, on=["chrom", "start", "end"], how="left")
    g["repeat_unit"] = g["repeat_unit"].fillna(0).astype(int)
    g["ecc_len"] = g["end"] - g["start"]

    csv_path = f"{args.prefix}.csv"
    g[["chrom", "start", "end", "read_number", "repeat_unit", "ecc_len"]].to_csv(
        csv_path, sep="\t", header=False, index=False)

    subprocess.run(["bedtools", "getfasta", "-fi", args.ref, "-bed", sites_bed,
                    "-fo", f"{args.prefix}.fasta"], check=True)
    os.remove(sites_bed)
    log(f"Wrote {len(g)} loci -> {csv_path} / {args.prefix}.fasta")


if __name__ == "__main__":
    main()
