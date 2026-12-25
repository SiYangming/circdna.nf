#!/usr/bin/env python3
"""Expand multi-seg loci; merge six engines into per-genome_key BED + segment TSV."""
from __future__ import annotations

import argparse
import os
import csv
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lib_anno import (
    ENGINES,
    OUT,
    ROOT,
    WORK,
    ensure_dirs,
    load_reference_map,
    locus_uid,
    open_maybe_gz,
    parse_organelle_chroms,
    parse_regions_field,
    resolve_genome_key,
)

SEG_COLS = [
    "genome_key",
    "engine",
    "sample",
    "haplotype",
    "parent_id",
    "segment_index",
    "n_segments",
    "chrom",
    "start",
    "end",
    "strand",
    "source_type",
    "uid",
    "status",
]


def _norm_strand(s: str | None) -> str:
    if s in ("+", "-"):
        return s
    return "."


def expand_row(engine: str, row_id: int, row: dict) -> tuple[list[dict], str | None]:
    """Return (segment dicts without genome_key/uid/status, error_reason|None)."""
    species = row.get("species", "")
    sample = row.get("sample", "")
    haplotype = row.get("haplotype", "NA")
    chrom = row.get("chrom", "")
    parent_id = f"{engine}:{row_id}"
    segs: list[tuple[str, int, int, str]] = []
    source_type = "single"

    if engine == "CircleSeeker":
        source_type = row.get("type") or "CircleSeeker"
        regions = row.get("Regions") or ""
        location = row.get("location") or ""
        if source_type in ("Cecc", "Mecc") or (
            chrom == "multi" or (regions and (";" in regions or "|" in regions))
        ):
            segs = parse_regions_field(regions)
            if not segs and location:
                segs = parse_regions_field(location)
            if not segs:
                return [], "parse_regions_failed"
        else:
            try:
                s_i, e_i = int(row["start"]), int(row["end"])
            except (ValueError, KeyError, TypeError):
                return [], "bad_coords"
            if e_i <= s_i:
                return [], "end_le_start"
            segs = [(chrom, s_i, e_i, _norm_strand(row.get("strand")))]

    elif engine == "FLEd":
        source_type = row.get("source_type") or "FLEd"
        if source_type == "MulsegFullJunction" or chrom == "multi":
            segs = parse_regions_field(row.get("regions") or "")
            if not segs:
                return [], "parse_regions_failed"
        else:
            try:
                s_i, e_i = int(row["start"]), int(row["end"])
            except (ValueError, KeyError, TypeError):
                return [], "bad_coords"
            if e_i <= s_i:
                return [], "end_le_start"
            segs = [(chrom, s_i, e_i, _norm_strand(row.get("strand")))]

    elif engine == "Flye":
        source_type = "Flye"
        try:
            cc = int(float(row.get("contig_count") or "1"))
        except ValueError:
            cc = 1
        loci = row.get("contig_loci") or ""
        if cc >= 2 and loci:
            segs = parse_regions_field(loci)
            if not segs:
                return [], "parse_contig_loci_failed"
            source_type = "Flye_multi"
        else:
            try:
                s_i, e_i = int(row["start"]), int(row["end"])
            except (ValueError, KeyError, TypeError):
                return [], "bad_coords"
            if e_i <= s_i:
                return [], "end_le_start"
            segs = [(chrom, s_i, e_i, _norm_strand(row.get("strand")))]

    else:
        # CIRCexplorer2, CircleFinder, find_circ
        source_type = engine
        try:
            s_i, e_i = int(row["start"]), int(row["end"])
        except (ValueError, KeyError, TypeError):
            return [], "bad_coords"
        if chrom == "multi":
            return [], "multi"
        if e_i <= s_i:
            return [], "end_le_start"
        segs = [(chrom, s_i, e_i, _norm_strand(row.get("strand")))]

    n = len(segs)
    out = []
    for i, (c, s, e, st) in enumerate(segs, start=1):
        # Amaranthus genome_key uses segment chrom for hap inference
        out.append(
            {
                "engine": engine,
                "sample": sample,
                "haplotype": haplotype,
                "parent_id": parent_id,
                "segment_index": i,
                "n_segments": n,
                "chrom": c,
                "start": s,
                "end": e,
                "strand": st,
                "source_type": source_type,
                "_species": species,
            }
        )
    return out, None


def process_engines(engines: list[str], refmap: dict, max_rows: int | None = None, input_dir: Path | None = None):
    # genome_key -> list of segment rows
    segments: dict[str, list] = defaultdict(list)
    unique: dict[str, dict] = defaultdict(dict)  # key -> uid
    organelle_rows = []
    invalid_rows = []
    stats = defaultdict(lambda: defaultdict(int))

    csv.field_size_limit(sys.maxsize)

    for engine in engines:
        in_dir = input_dir or (ROOT / "inputs" / "engine_tables")
        cand = [in_dir / f"{engine}.tsv.gz", in_dir / f"{engine}.tsv"]
        path = next((p for p in cand if p.exists()), cand[0])
        if not path.exists():
            print(f"[skip] missing {path}", file=sys.stderr)
            continue
        print(f"[01] {engine}")
        with open_maybe_gz(path) as fh:
            reader = csv.DictReader(fh, delimiter="\t")
            for row_id, row in enumerate(reader, start=1):
                if max_rows is not None and row_id > max_rows:
                    break
                segs, err = expand_row(engine, row_id, row)
                if err:
                    invalid_rows.append(
                        [
                            engine,
                            row_id,
                            row.get("species", ""),
                            row.get("haplotype", ""),
                            row.get("chrom", ""),
                            row.get("start", ""),
                            row.get("end", ""),
                            err,
                        ]
                    )
                    stats["UNRESOLVED"]["n_invalid_parents"] += 1
                    continue
                for seg in segs:
                    species = seg.pop("_species")
                    gkey = resolve_genome_key(species, seg["haplotype"], seg["chrom"])
                    stats[gkey or "UNRESOLVED"]["n_segment_rows"] += 1
                    if gkey is None or gkey not in refmap:
                        invalid_rows.append(
                            [
                                engine,
                                row_id,
                                species,
                                seg["haplotype"],
                                seg["chrom"],
                                seg["start"],
                                seg["end"],
                                "unresolved_genome_key",
                            ]
                        )
                        stats[gkey or "UNRESOLVED"]["n_invalid"] += 1
                        continue
                    org = parse_organelle_chroms(refmap[gkey].get("organelle_chroms", ""))
                    uid = locus_uid(seg["chrom"], seg["start"], seg["end"], seg["strand"])
                    if seg["chrom"] in org:
                        organelle_rows.append(
                            [
                                engine,
                                row_id,
                                species,
                                seg["haplotype"],
                                seg["chrom"],
                                seg["start"],
                                seg["end"],
                                seg["strand"],
                                gkey,
                                seg["segment_index"],
                            ]
                        )
                        stats[gkey]["n_organelle"] += 1
                        seg_row = {
                            **seg,
                            "genome_key": gkey,
                            "uid": uid,
                            "status": "organelle",
                        }
                        segments[gkey].append(seg_row)
                        continue

                    unique[gkey][(seg["chrom"], seg["start"], seg["end"], seg["strand"])] = uid
                    stats[gkey]["n_annotatable"] += 1
                    segments[gkey].append(
                        {
                            **seg,
                            "genome_key": gkey,
                            "uid": uid,
                            "status": "ok",
                        }
                    )

    # write outputs
    (WORK / "segments").mkdir(parents=True, exist_ok=True)
    (WORK / "beds").mkdir(parents=True, exist_ok=True)

    for gkey, rows in segments.items():
        seg_path = WORK / "segments" / f"{gkey}.tsv"
        with open(seg_path, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=SEG_COLS, delimiter="\t", lineterminator="\n")
            w.writeheader()
            for r in rows:
                w.writerow({k: r.get(k, "") for k in SEG_COLS})
        print(f"[segments] {gkey}\t{len(rows)}\t{seg_path}")

    for gkey, loci in unique.items():
        bed_path = WORK / "beds" / f"{gkey}.bed"
        with open(bed_path, "w") as fh:
            for (chrom, start, end, strand), uid in sorted(
                loci.items(), key=lambda x: (x[0][0], x[0][1], x[0][2])
            ):
                # Always BED6 so bedtools accepts mixed-strand genomes
                st = strand if strand in ("+", "-") else "."
                fh.write(f"{chrom}\t{start}\t{end}\t{uid}\t0\t{st}\n")
        stats[gkey]["n_unique"] = len(loci)
        print(f"[bed] {gkey}\t{len(loci)}\t{bed_path}")

    with open(WORK / "organelle" / "segments.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(
            [
                "engine",
                "row_id",
                "species",
                "haplotype",
                "chrom",
                "start",
                "end",
                "strand",
                "genome_key",
                "segment_index",
            ]
        )
        w.writerows(organelle_rows)

    with open(WORK / "invalid" / "parents.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(
            ["engine", "row_id", "species", "haplotype", "chrom", "start", "end", "reason"]
        )
        w.writerows(invalid_rows)

    with open(OUT / "tsv_to_bed_stats.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(
            [
                "genome_key",
                "n_segment_rows",
                "n_annotatable",
                "n_unique",
                "n_organelle",
                "n_invalid",
            ]
        )
        for gkey, st in sorted(stats.items()):
            w.writerow(
                [
                    gkey,
                    st.get("n_segment_rows", 0),
                    st.get("n_annotatable", 0),
                    st.get("n_unique", 0),
                    st.get("n_organelle", 0),
                    st.get("n_invalid", 0) + st.get("n_invalid_parents", 0),
                ]
            )
    print(f"[01] wrote {OUT / 'tsv_to_bed_stats.tsv'}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--engines", nargs="*", default=ENGINES)
    ap.add_argument("--max-rows", type=int, default=None)
    ap.add_argument("--input-dir", default=None, help="directory with {engine}.tsv.gz (default: inputs/engine_tables or ECC_INPUT_DIR)")
    args = ap.parse_args()
    ensure_dirs()
    refmap = load_reference_map()
    input_dir = Path(args.input_dir or os.environ.get("ECC_INPUT_DIR") or (ROOT / "inputs" / "engine_tables"))
    process_engines(args.engines, refmap, max_rows=args.max_rows, input_dir=input_dir)


if __name__ == "__main__":
    main()
