#!/usr/bin/env python3
"""Assemble merged annotated tables from original merged inputs + annotation caches.

Outputs:
  OUT/eccDNA_all_engines_dedup_annotated.tsv.gz
  OUT/eccDNA_all_engines_multiseg_segments_annotated.tsv.gz
  OUT/annotation_summary.tsv
"""
from __future__ import annotations

import argparse
import csv
import gzip
import os
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lib_anno import (
    ANNOTATION_COLS,
    CACHE_COLS,
    GTF_COLS,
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

ORGANELLE_VALUES = {}
for c in CACHE_COLS:
    if c.startswith("GTF_ov_"):
        ORGANELLE_VALUES[c] = "0"
    elif c in ("GTF_feature_main", "GTF_biotype_main"):
        ORGANELLE_VALUES[c] = "organelle"
    elif c in ("GTF_feature_detail", "GTF_biotype_detail"):
        ORGANELLE_VALUES[c] = "NA"
    elif c in ("repeat_hit", "repeat_classes", "n_repeat_classes"):
        ORGANELLE_VALUES[c] = "NA"
    elif c == "anno_status":
        ORGANELLE_VALUES[c] = "skipped_organelle"
    else:
        ORGANELLE_VALUES[c] = ""

UNANNOTATED_VALUES = {}
for c in CACHE_COLS:
    if c.startswith("GTF_ov_"):
        UNANNOTATED_VALUES[c] = "0"
    elif c in ("GTF_feature_main", "GTF_feature_detail", "GTF_biotype_main", "GTF_biotype_detail"):
        UNANNOTATED_VALUES[c] = "NA"
    elif c in ("repeat_hit", "repeat_classes", "n_repeat_classes"):
        UNANNOTATED_VALUES[c] = "NA"
    elif c == "anno_status":
        UNANNOTATED_VALUES[c] = "unannotated"
    else:
        UNANNOTATED_VALUES[c] = ""


class CacheReader:
    """Read a coordinate-sorted annotation cache and fetch rows at a coordinate."""

    def __init__(self, path: Path):
        self.fh = gzip.open(path, "rt")
        self.header = self.fh.readline().rstrip("\n").split("\t")
        self.idx = {c: i for i, c in enumerate(self.header)}
        self.idx_strand = self.idx.get("strand", -1)
        self.col_idx = [self.idx.get(c, -1) for c in CACHE_COLS]
        self.next_item = self._read()
        self.last_coord = None
        self.last_matches = []
        self.last_strand = None
        self.last_pick = None

    def _read(self):
        line = self.fh.readline()
        if not line:
            return None
        p = line.rstrip("\n").split("\t")
        try:
            coord = (p[self.idx["chrom"]], int(p[self.idx["start"]]), int(p[self.idx["end"]]))
        except (ValueError, IndexError):
            return self._read()
        strand = p[self.idx_strand] if self.idx_strand >= 0 else "."
        vals = [p[j] if j >= 0 and j < len(p) else "" for j in self.col_idx]
        return coord, strand, vals

    def get(self, coord, strand):
        if coord == self.last_coord and strand == self.last_strand:
            return self.last_pick
        if coord == self.last_coord and strand != self.last_strand:
            matches = self.last_matches
        else:
            while self.next_item is not None and self.next_item[0] < coord:
                self.next_item = self._read()
            matches = []
            while self.next_item is not None and self.next_item[0] == coord:
                matches.append((self.next_item[1], self.next_item[2]))
                self.next_item = self._read()
            self.last_coord = coord
            self.last_matches = matches
            self.last_strand = None
        pick = None
        for st, vals in matches:
            if st == strand:
                pick = vals
                break
        if pick is None and matches:
            # prefer '.' then first
            for st, vals in matches:
                if st == ".":
                    pick = vals
                    break
            if pick is None:
                pick = matches[0][1]
        self.last_strand = strand
        self.last_pick = pick
        return pick

    def close(self):
        self.fh.close()


def process_table(
    table: str,
    in_path: Path,
    out_path: Path,
    refmap: dict,
    organelle_map: dict,
    summary: dict,
):
    if not in_path.exists():
        raise SystemExit(f"missing merged input: {in_path}")
    print(f"[12] assembling {table}: {in_path}", flush=True)
    readers_old = {}
    readers_new = {}
    tmp = out_path.with_suffix(out_path.suffix + f".tmp.{os.getpid()}")

    def get_cache(gkey):
        if gkey not in readers_old:
            op = WORK / "reuse" / f"{gkey}.old_annotations.tsv.gz"
            np = WORK / "new_annotations" / f"{gkey}.uid_annotations.tsv.gz"
            readers_old[gkey] = CacheReader(op) if op.exists() else None
            readers_new[gkey] = CacheReader(np) if np.exists() else None
        return readers_old[gkey], readers_new[gkey]

    buf = []
    with gzip.open(in_path, "rt") as fin, gzip.open(tmp, "wt", newline="", compresslevel=1) as fout:
        header = fin.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(header)}
        fout.write("\t".join(header + ANNOTATION_COLS) + "\n")
        last_coord = {}
        for row_no, line in enumerate(fin, start=1):
            if row_no % 2_000_000 == 0:
                print(f"[12] {table} rows={row_no:,}", flush=True)
            f = line.rstrip("\n").split("\t")
            if len(f) < len(header):
                f += [""] * (len(header) - len(f))
            species = f[idx["species"]].strip()
            hap = f[idx["haplotype"]].strip() if "haplotype" in idx else "NA"
            chrom = f[idx["chrom"]].strip()
            start = int(float(f[idx["start"]]))
            end = int(float(f[idx["end"]]))
            strand = f[idx["strand"]].strip() if "strand" in idx else "."
            if strand not in ("+", "-"):
                strand = "."
            gkey = resolve_genome_key(species, hap, chrom)
            st = summary[(gkey or "UNRESOLVED", table)]
            st["total_rows"] += 1
            if gkey is None or gkey not in refmap:
                st["unannotated"] += 1
                vals = [UNANNOTATED_VALUES[c] for c in CACHE_COLS]
                src = "unannotated"
            elif chrom in organelle_map.get(gkey, set()):
                st["organelle"] += 1
                vals = [ORGANELLE_VALUES[c] for c in CACHE_COLS]
                src = "organelle"
            else:
                coord = (chrom, start, end)
                prev = last_coord.get(gkey)
                if prev is not None and coord < prev:
                    raise SystemExit(f"{gkey}: input not coordinate-sorted at {coord} after {prev}")
                last_coord[gkey] = coord
                old_r, new_r = get_cache(gkey)
                pick = new_r.get(coord, strand) if new_r is not None else None
                if pick is not None:
                    vals = pick
                    src = "new_supplement"
                    st["new_supplement"] += 1
                else:
                    pick = old_r.get(coord, strand) if old_r is not None else None
                    if pick is not None:
                        vals = pick
                        src = "reused_old"
                        st["reused_old"] += 1
                    else:
                        vals = [UNANNOTATED_VALUES[c] for c in CACHE_COLS]
                        src = "unannotated"
                        st["unannotated"] += 1
            buf.append("\t".join(f + vals + [src]) + "\n")
            if len(buf) >= 1000:
                fout.write("".join(buf))
                buf = []
        if buf:
            fout.write("".join(buf))
    for r in list(readers_old.values()) + list(readers_new.values()):
        if r is not None:
            r.close()
    os.replace(tmp, out_path)
    print(f"[12] wrote {out_path}", flush=True)


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input-dir", default=str(INPUT_DIR))
    ap.add_argument("--out-dir", default=str(OUT))
    args = ap.parse_args()
    input_dir = Path(args.input_dir)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    ensure_dirs()
    refmap = load_reference_map()
    organelle_map = {gk: parse_organelle_chroms(r.get("organelle_chroms", "")) for gk, r in refmap.items()}
    summary = defaultdict(lambda: {
        "total_rows": 0, "reused_old": 0, "new_supplement": 0,
        "organelle": 0, "unannotated": 0,
    })
    process_table(
        "dedup_locus",
        input_dir / DEDUP_NAME,
        out_dir / "eccDNA_all_engines_dedup_annotated.tsv.gz",
        refmap, organelle_map, summary,
    )
    process_table(
        "multiseg_segment",
        input_dir / MULTI_NAME,
        out_dir / "eccDNA_all_engines_multiseg_segments_annotated.tsv.gz",
        refmap, organelle_map, summary,
    )
    out_summary = out_dir / "annotation_summary.tsv"
    with open(out_summary, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["genome_key", "table", "total_rows", "reused_old", "new_supplement", "organelle", "unannotated"])
        for (gkey, table), st in sorted(summary.items()):
            w.writerow([
                gkey, table, st["total_rows"], st["reused_old"],
                st["new_supplement"], st["organelle"], st["unannotated"],
            ])
    print(f"[12] wrote {out_summary}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
