#!/usr/bin/env python3
"""Build per-genome missing-locus BEDs from merged dedup + multiseg tables.

Only loci NOT covered by reusable old annotations (WORK/reuse/*.old_annotations.tsv.gz)
are written to WORK/beds/{genome_key}.bed for supplemental annotation.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import os
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lib_anno import (
    INPUT_DIR,
    OUT,
    WORK,
    ensure_dirs,
    load_reference_map,
    locus_uid,
    parse_organelle_chroms,
    resolve_genome_key,
)

DEDUP_NAME = "eccDNA_all_engines_dedup.tsv.gz"
MULTI_NAME = "eccDNA_all_engines_multiseg_segments.tsv.gz"


class OldCoordReader:
    """Stream sorted old_annotations cache, return all rows at a coordinate."""

    def __init__(self, path: Path):
        self.fh = gzip.open(path, "rt")
        self.header = self.fh.readline().rstrip("\n").split("\t")
        self.next_item = self._read()
        self.last_coord = None
        self.last_matches = []

    def _read(self):
        line = self.fh.readline()
        if not line:
            return None
        p = line.rstrip("\n").split("\t")
        try:
            return (p[0], int(p[1]), int(p[2])), p
        except (ValueError, IndexError):
            return self._read()

    def get(self, coord):
        if coord == self.last_coord:
            return self.last_matches
        while self.next_item is not None and self.next_item[0] < coord:
            self.next_item = self._read()
        matches = []
        while self.next_item is not None and self.next_item[0] == coord:
            matches.append(self.next_item[1])
            self.next_item = self._read()
        self.last_coord = coord
        self.last_matches = matches
        return matches

    def close(self):
        self.fh.close()


def _norm_strand(s: str) -> str:
    return s if s in ("+", "-") else "."


def _iter_gz_rows(path: Path):
    with gzip.open(path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(header)}
        for line in fh:
            yield idx, line.rstrip("\n").split("\t")


def process_table(
    table: str,
    in_path: Path,
    refmap: dict,
    raw_dir: Path,
    stats: dict,
    invalid_path: Path,
):
    if not in_path.exists():
        raise SystemExit(f"missing merged input: {in_path}")
    print(f"[02] reading {table}: {in_path}", flush=True)
    readers: dict[str, OldCoordReader | None] = {}
    writers: dict[str, object] = {}
    cur_gkey = None
    organelle_map = {}
    for gk, row in refmap.items():
        organelle_map[gk] = parse_organelle_chroms(row.get("organelle_chroms", ""))
    invalid_fh = open(invalid_path, "a")
    invalid_fh.write("table\trow\tgenome_key\tspecies\thaplotype\tchrom\tstart\tend\treason\n")

    def get_reader(gkey):
        if gkey not in readers:
            p = WORK / "reuse" / f"{gkey}.old_annotations.tsv.gz"
            readers[gkey] = OldCoordReader(p) if p.exists() else None
        return readers[gkey]

    def get_writer(gkey):
        if gkey not in writers:
            raw_dir.mkdir(parents=True, exist_ok=True)
            writers[gkey] = open(raw_dir / f"{table}_{gkey}.tsv", "a")
        return writers[gkey]

    try:
        for row_no, (idx, f) in enumerate(_iter_gz_rows(in_path), start=1):
            if row_no % 2_000_000 == 0:
                print(f"[02] {table} rows={row_no:,}", flush=True)
            if len(f) < len(idx):
                f = f + [""] * (len(idx) - len(f))
            species = f[idx["species"]].strip()
            hap = f[idx.get("haplotype", 0)].strip() if "haplotype" in idx else "NA"
            chrom = f[idx["chrom"]].strip()
            try:
                start = int(float(f[idx["start"]]))
                end = int(float(f[idx["end"]]))
            except (ValueError, TypeError):
                invalid_fh.write(f"{table}\t{row_no}\t\t{species}\t{hap}\t{chrom}\t\t\tbad_coords\n")
                continue
            strand = _norm_strand(f[idx["strand"]].strip()) if "strand" in idx else "."
            gkey = resolve_genome_key(species, hap, chrom)
            if gkey is None or gkey not in refmap:
                invalid_fh.write(f"{table}\t{row_no}\t{gkey or ''}\t{species}\t{hap}\t{chrom}\t{start}\t{end}\tunresolved_genome_key\n")
                continue
            st = stats[(gkey, table)]
            st["total_rows"] += 1
            if end <= start:
                invalid_fh.write(f"{table}\t{row_no}\t{gkey}\t{species}\t{hap}\t{chrom}\t{start}\t{end}\tend_le_start\n")
                continue
            if chrom in ("multi", "NA", ""):
                invalid_fh.write(f"{table}\t{row_no}\t{gkey}\t{species}\t{hap}\t{chrom}\t{start}\t{end}\tbad_chrom\n")
                continue
            if chrom in organelle_map.get(gkey, set()):
                st["organelle_rows"] += 1
                continue
            coord = (chrom, start, end)
            reader = get_reader(gkey)
            matches = reader.get(coord) if reader is not None else []
            if matches:
                st["reusable_rows"] += 1
                continue
            st["missing_rows"] += 1
            uid = locus_uid(chrom, start, end, strand)
            if table == "dedup_locus":
                source_key = f"row{row_no}"
            else:
                source_key = f[idx["segment_uid"]] if "segment_uid" in idx else f"row{row_no}"
            w = get_writer(gkey)
            w.write(f"{uid}\t{chrom}\t{start}\t{end}\t{strand}\t{source_key}\n")
    finally:
        for r in readers.values():
            if r is not None:
                r.close()
        for w in writers.values():
            w.close()
        invalid_fh.close()


def finalize_missing(refmap: dict, raw_dir: Path, stats: dict, sort_threads: int = 4):
    missing_dir = WORK / "missing"
    beds_dir = WORK / "beds"
    missing_dir.mkdir(parents=True, exist_ok=True)
    beds_dir.mkdir(parents=True, exist_ok=True)
    tmp_root = WORK / "tmp_missing"
    tmp_root.mkdir(parents=True, exist_ok=True)
    env = dict(os.environ)
    env["LC_ALL"] = "C"

    # per genome key: sort combined rows by chrom,start,end and emit bed + missing tsv.gz
    for gkey in sorted(refmap.keys()):
        parts = [
            raw_dir / f"dedup_locus_{gkey}.tsv",
            raw_dir / f"multiseg_segment_{gkey}.tsv",
        ]
        # per-table unique missing uid counts
        for table, p in zip(("dedup_locus", "multiseg_segment"), parts):
            if p.exists():
                uids = set()
                with open(p) as fh:
                    for line in fh:
                        uids.add(line.split("\t", 1)[0])
                stats[(gkey, table)]["unique_missing_loci"] = len(uids)
            else:
                stats[(gkey, table)]["unique_missing_loci"] = 0
        parts_exist = [str(p) for p in parts if p.exists() and p.stat().st_size > 0]
        bed_path = beds_dir / f"{gkey}.bed"
        miss_path = missing_dir / f"{gkey}.tsv.gz"
        if not parts_exist:
            if bed_path.exists():
                bed_path.unlink()
            if miss_path.exists():
                miss_path.unlink()
            continue
        tmp_in = tmp_root / f"{gkey}.input.tsv"
        tmp_sorted = tmp_root / f"{gkey}.sorted.tsv"
        with open(tmp_in, "wb") as fout:
            subprocess.check_call(["cat"] + parts_exist, stdout=fout)
        with open(tmp_sorted, "w") as fout:
            subprocess.check_call(
                [
                    "sort", "-t", "\t", "-k2,2", "-k3,3n", "-k4,4n", "-k5,5", "-k1,1",
                    "--parallel", str(sort_threads), "-S", "2G", "-T", str(tmp_root), str(tmp_in),
                ],
                stdout=fout,
                env=env,
            )
        os.unlink(tmp_in)
        seen_uid = set()
        seen_bed = set()
        tmp_miss = miss_path.with_suffix(miss_path.suffix + f".tmp.{os.getpid()}")
        with open(tmp_sorted) as fin, gzip.open(tmp_miss, "wt", compresslevel=3) as mgz, open(bed_path, "w") as fbed:
            mgz.write("uid\tchrom\tstart\tend\tstrand\tsource_key\n")
            for line in fin:
                p = line.rstrip("\n").split("\t")
                if len(p) < 6:
                    continue
                uid, chrom, start, end, strand, source_key = p[:6]
                if uid in seen_uid:
                    continue
                seen_uid.add(uid)
                mgz.write("\t".join([uid, chrom, start, end, strand, source_key]) + "\n")
                bkey = (chrom, start, end, strand)
                if bkey in seen_bed:
                    continue
                seen_bed.add(bkey)
                fbed.write(f"{chrom}\t{start}\t{end}\t{uid}\t0\t{strand}\n")
        os.replace(tmp_miss, miss_path)
        os.unlink(tmp_sorted)
        print(f"[02] {gkey}: missing_unique={len(seen_uid):,} bed={len(seen_bed):,}", flush=True)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input-dir", default=str(INPUT_DIR))
    ap.add_argument("--sort-threads", type=int, default=4)
    args = ap.parse_args()
    input_dir = Path(args.input_dir)
    ensure_dirs()
    refmap = load_reference_map()
    raw_dir = WORK / "missing" / "raw"
    if raw_dir.exists():
        for p in raw_dir.glob("*"):
            p.unlink()
    raw_dir.mkdir(parents=True, exist_ok=True)
    invalid_path = WORK / "invalid" / "targets.tsv"
    invalid_path.parent.mkdir(parents=True, exist_ok=True)
    stats = defaultdict(lambda: {
        "total_rows": 0, "reusable_rows": 0, "missing_rows": 0,
        "organelle_rows": 0, "unique_missing_loci": 0,
    })
    process_table("dedup_locus", input_dir / DEDUP_NAME, refmap, raw_dir, stats, invalid_path)
    process_table("multiseg_segment", input_dir / MULTI_NAME, refmap, raw_dir, stats, invalid_path)
    # include all keys even if no rows
    for gkey in refmap:
        for table in ("dedup_locus", "multiseg_segment"):
            stats[(gkey, table)]
    finalize_missing(refmap, raw_dir, stats, sort_threads=args.sort_threads)

    out_stats = OUT / "target_stats.tsv"
    out_stats.parent.mkdir(parents=True, exist_ok=True)
    with open(out_stats, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["genome_key", "table", "total_rows", "reusable_rows", "missing_rows", "organelle_rows", "unique_missing_loci"])
        for (gkey, table), st in sorted(stats.items()):
            w.writerow([
                gkey, table, st["total_rows"], st["reusable_rows"],
                st["missing_rows"], st["organelle_rows"], st["unique_missing_loci"],
            ])
    print(f"[02] wrote {out_stats}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
