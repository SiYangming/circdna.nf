#!/usr/bin/env python3
"""Join HOMER + repeat hits onto per-genome segment tables; write species outputs."""
from __future__ import annotations

import argparse
import csv
import gzip
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lib_anno import OUT, WORK, ensure_dirs, load_reference_map

HOMER_KEEP = [
    "Annotation",
    "Detailed Annotation",
    "Distance to TSS",
    "Nearest PromoterID",
    "Gene Name",
    "Gene Alias",
    "Gene Description",
    "Gene Type",
]


def load_homer(path: Path) -> dict:
    out = {}
    if not path.exists():
        return out
    with open(path, newline="") as fh:
        pos = fh.tell()
        first = fh.readline()
        while first.startswith("#"):
            pos = fh.tell()
            first = fh.readline()
        fh.seek(pos)
        reader = csv.DictReader(fh, delimiter="\t")
        if not reader.fieldnames:
            return out
        pid_col = "PeakID" if "PeakID" in reader.fieldnames else reader.fieldnames[0]
        for row in reader:
            pid = row.get(pid_col, "")
            if not pid:
                continue
            # peaks_homer.bed 对纯数字 uid 加了 'u' 前缀，回连时剥掉
            if len(pid) > 1 and pid[0] == "u" and pid[1:].isdigit():
                pid = pid[1:]
            out[pid] = {k: row.get(k, "") for k in HOMER_KEEP}
    return out


def load_repeat_uids(gkey: str) -> set:
    p = WORK / "repeats" / f"{gkey}.uid_hit.txt"
    if not p.exists():
        return set()
    return {line.strip() for line in open(p) if line.strip()}


def merge_genome(gkey: str, refmap: dict) -> tuple[list, list]:
    seg_path = WORK / "segments" / f"{gkey}.tsv"
    if not seg_path.exists():
        return [], []

    homer = load_homer(WORK / "homer" / f"{gkey}.txt")
    repeats = load_repeat_uids(gkey)
    run_h = refmap.get(gkey, {}).get("run_homer") == "1"
    run_r = refmap.get(gkey, {}).get("run_repeat") == "1"

    out_path = OUT / f"{gkey}_annotated.tsv.gz"
    species_stats = defaultdict(int)
    engine_stats = defaultdict(lambda: defaultdict(int))

    with open(seg_path, newline="") as inf, gzip.open(out_path, "wt", newline="", compresslevel=3) as outf:
        reader = csv.DictReader(inf, delimiter="\t")
        base = list(reader.fieldnames or [])
        extra = [c for c in HOMER_KEEP + ["repeat_hit", "anno_status"] if c not in base]
        writer = csv.DictWriter(
            outf,
            fieldnames=base + extra,
            delimiter="\t",
            lineterminator="\n",
            extrasaction="ignore",
        )
        writer.writeheader()

        for row in reader:
            species_stats["n_segment_rows"] += 1
            eng = row.get("engine", "")
            engine_stats[eng]["n_segment_rows"] += 1
            status = row.get("status", "ok")
            uid = row.get("uid", "")
            out = dict(row)
            for k in HOMER_KEEP:
                out[k] = ""
            out["repeat_hit"] = "NA"
            out["anno_status"] = status

            if status == "organelle":
                out["anno_status"] = "skipped_organelle"
                species_stats["n_organelle"] += 1
                engine_stats[eng]["n_organelle"] += 1
            elif status == "ok":
                h = homer.get(uid, {})
                for k in HOMER_KEEP:
                    out[k] = h.get(k, "")
                if h:
                    out["anno_status"] = "annotated"
                    species_stats["n_homer_joined"] += 1
                    engine_stats[eng]["n_homer_joined"] += 1
                    ann = (h.get("Annotation") or "").strip()
                    gname = (h.get("Gene Name") or "").strip()
                    if gname and gname not in (".", "NA"):
                        species_stats["n_gene_named"] += 1
                        engine_stats[eng]["n_gene_named"] += 1
                    if ann and ann != "NA" and "Intergenic" not in ann:
                        species_stats["n_non_intergenic"] += 1
                        engine_stats[eng]["n_non_intergenic"] += 1
                else:
                    out["anno_status"] = "pending_homer" if run_h else "no_homer"
                    species_stats["n_pending"] += 1
                    engine_stats[eng]["n_pending"] += 1

                if run_r:
                    out["repeat_hit"] = "1" if uid in repeats else "0"
                    if out["repeat_hit"] == "1":
                        species_stats["n_repeat_hit"] += 1
                        engine_stats[eng]["n_repeat_hit"] += 1
                else:
                    out["repeat_hit"] = "NA"

            writer.writerow(out)

    bed = WORK / "beds" / f"{gkey}.bed"
    n_unique = sum(1 for _ in open(bed)) if bed.exists() else 0
    species_stats["n_unique"] = n_unique

    print(f"[05] wrote {out_path}")
    species_row = [
        gkey,
        species_stats.get("n_segment_rows", 0),
        species_stats.get("n_unique", 0),
        species_stats.get("n_homer_joined", 0),
        species_stats.get("n_non_intergenic", 0),
        species_stats.get("n_gene_named", 0),
        species_stats.get("n_repeat_hit", 0),
        species_stats.get("n_organelle", 0),
        species_stats.get("n_pending", 0),
    ]
    engine_rows = []
    for eng, st in sorted(engine_stats.items()):
        engine_rows.append(
            [
                eng,
                gkey,
                st.get("n_segment_rows", 0),
                st.get("n_homer_joined", 0),
                st.get("n_non_intergenic", 0),
                st.get("n_gene_named", 0),
                st.get("n_repeat_hit", 0),
                st.get("n_organelle", 0),
                st.get("n_pending", 0),
            ]
        )
    return species_row, engine_rows


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genome-key", nargs="*", default=None)
    args = ap.parse_args()
    ensure_dirs()
    refmap = load_reference_map()
    keys = (
        list(args.genome_key)
        if args.genome_key
        else sorted(p.stem for p in (WORK / "segments").glob("*.tsv"))
    )

    species_rows = []
    engine_rows = []
    for gkey in keys:
        print(f"[05] merge {gkey}")
        srow, erows = merge_genome(gkey, refmap)
        if srow:
            species_rows.append(srow)
            engine_rows.extend(erows)

    with open(OUT / "summary_species.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(
            [
                "genome_key",
                "n_segment_rows",
                "n_unique",
                "n_homer_joined",
                "n_non_intergenic",
                "n_gene_named",
                "n_repeat_hit",
                "n_organelle_recorded",
                "n_pending_homer",
            ]
        )
        w.writerows(species_rows)

    with open(OUT / "summary_engine_species.tsv", "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(
            [
                "engine",
                "genome_key",
                "n_segment_rows",
                "n_homer_joined",
                "n_non_intergenic",
                "n_gene_named",
                "n_repeat_hit",
                "n_organelle_recorded",
                "n_pending_homer",
            ]
        )
        w.writerows(engine_rows)

    print(f"[05] wrote {OUT / 'summary_species.tsv'}")
    print(f"[05] wrote {OUT / 'summary_engine_species.tsv'}")


if __name__ == "__main__":
    main()
