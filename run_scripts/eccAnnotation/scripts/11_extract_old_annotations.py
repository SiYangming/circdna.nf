#!/usr/bin/env python3
"""Extract reusable coordinate-keyed annotations from archived old per-genome tables.

Input : OLD_OUT/{genome_key}_annotated.tsv.gz (read-only archive)
Output: WORK/reuse/{genome_key}.old_annotations.tsv.gz  (sorted chrom,start,end,strand)
        OUT/old_annotation_reuse_stats.tsv
"""
from __future__ import annotations

import argparse
import csv
import gzip
import os
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lib_anno import (
    CACHE_COLS,
    GTF_COLS,
    GTF_FEATURES,
    GTF_BIOTYPES,
    OLD_OUT,
    OUT,
    WORK,
    ensure_dirs,
    load_reference_map,
)

KEY_COLS = ["chrom", "start", "end", "strand"]
_OUT_COLS = KEY_COLS + CACHE_COLS


def _default_for(col: str):
    if col in ("repeat_hit", "repeat_classes", "n_repeat_classes"):
        return "NA"
    if col.startswith("GTF_ov_"):
        return "0"
    if col in ("GTF_feature_main", "GTF_feature_detail", "GTF_biotype_main", "GTF_biotype_detail"):
        return "NA"
    if col == "anno_status":
        return ""
    return ""


def _norm_strand(value: str) -> str:
    return value if value in ("+", "-") else "."


def _is_valid_annotation(rec: dict) -> bool:
    st = (rec.get("anno_status") or "").strip()
    if st in ("skipped_organelle", "pending_homer", "no_homer"):
        return False
    ann = (rec.get("Annotation") or "").strip()
    if ann and ann not in ("NA", "pending", "."):
        return True
    gtf_main = (rec.get("GTF_feature_main") or "").strip()
    if gtf_main and gtf_main not in ("NA", "organelle"):
        return True
    if st == "annotated":
        return True
    return False


def _rank(rec: dict) -> tuple:
    st = (rec.get("anno_status") or "").strip()
    ann = (rec.get("Annotation") or "").strip()
    return (
        1 if st == "annotated" else 0,
        1 if ann and ann not in ("NA", "pending", ".") else 0,
        1 if (rec.get("GTF_feature_main") or "").strip() not in ("", "NA", "organelle") else 0,
    )


def extract_one(gkey: str, old_path: Path, out_dir: Path, tmp_root: Path, sort_threads: int = 4) -> dict:
    out_path = out_dir / f"{gkey}.old_annotations.tsv.gz"
    if not old_path.exists():
        return {
            "genome_key": gkey,
            "old_rows": 0,
            "unique_coords": 0,
            "reusable_coords": 0,
            "status_counts": "missing_old_table",
            "cache": "",
        }
    tmp_root.mkdir(parents=True, exist_ok=True)
    tmp_raw = tmp_root / f"{gkey}.raw.tsv"
    tmp_sorted = tmp_root / f"{gkey}.sorted.tsv"
    old_rows = 0
    status_counts: Counter[str] = Counter()
    write_buf: list[str] = []

    def flush(fh):
        nonlocal write_buf
        if write_buf:
            fh.write("".join(write_buf))
            write_buf = []

    with gzip.open(old_path, "rt") as fin, open(tmp_raw, "w") as fout:
        header = fin.readline().rstrip("\n").split("\t")
        idx = {name: i for i, name in enumerate(header)}
        need = ["chrom", "start", "end"]
        for c in need:
            if c not in idx:
                raise SystemExit(f"{old_path} missing column {c}")
        has_strand = "strand" in idx
        i_status = idx.get("anno_status", idx.get("status", -1))
        col_idx = [idx.get(c, -1) for c in CACHE_COLS]
        defaults = [_default_for(c) for c in CACHE_COLS]
        for line in fin:
            f = line.rstrip("\n").split("\t")
            if len(f) < len(header):
                f += [""] * (len(header) - len(f))
            old_rows += 1
            status = f[i_status].strip() if i_status >= 0 and i_status < len(f) else ""
            status_counts[status or "NA"] += 1
            if status == "skipped_organelle":
                continue
            chrom = f[idx["chrom"]].strip()
            if chrom in ("", "NA", "multi"):
                continue
            try:
                start_i = int(float(f[idx["start"]]))
                end_i = int(float(f[idx["end"]]))
            except (TypeError, ValueError):
                continue
            if end_i <= start_i:
                continue
            strand = _norm_strand(f[idx["strand"]].strip()) if has_strand else "."
            rec = {}
            vals = []
            for c, j, d in zip(CACHE_COLS, col_idx, defaults):
                v = f[j] if j >= 0 and j < len(f) else d
                if c == "anno_status" and not v.strip():
                    v = status
                v = (v or "").replace("\t", " ").replace("\n", " ")
                rec[c] = v
                vals.append(v)
            if not _is_valid_annotation(rec):
                continue
            write_buf.append("\t".join([chrom, str(start_i), str(end_i), strand] + vals) + "\n")
            if len(write_buf) >= 20000:
                flush(fout)
        flush(fout)

    env = dict(os.environ)
    env["LC_ALL"] = "C"
    with open(tmp_sorted, "w") as fout:
        subprocess.check_call(
            [
                "sort",
                "-t", "\t",
                "-k1,1",
                "-k2,2n",
                "-k3,3n",
                "-k4,4",
                "--parallel", str(sort_threads),
                "-S", "4G",
                "-T", str(tmp_root),
                str(tmp_raw),
            ],
            stdout=fout,
            env=env,
        )
    os.unlink(tmp_raw)

    out_path.parent.mkdir(parents=True, exist_ok=True)
    unique_keys = 0
    unique_intervals = set()
    last_key = None
    best_rec = None
    best_rank = None
    last_interval = None

    def emit_best(fh, key, rec):
        if rec is None:
            return
        fh.write("\t".join([key[0], str(key[1]), str(key[2]), key[3]] + [rec[c] for c in CACHE_COLS]) + "\n")

    tmp_gz = out_path.with_suffix(out_path.suffix + f".tmp.{os.getpid()}")
    with open(tmp_sorted) as fin, gzip.open(tmp_gz, "wt", compresslevel=3) as fout:
        fout.write("\t".join(_OUT_COLS) + "\n")
        for line in fin:
            p = line.rstrip("\n").split("\t")
            if len(p) < len(_OUT_COLS):
                continue
            key = (p[0], int(p[1]), int(p[2]), p[3])
            rec = {c: p[4 + j] for j, c in enumerate(CACHE_COLS)}
            if key != last_key:
                emit_best(fout, last_key, best_rec) if last_key is not None else None
                if last_key is not None and (last_key[0], last_key[1], last_key[2]) != last_interval:
                    unique_intervals.add((last_key[0], last_key[1], last_key[2]))
                    last_interval = (last_key[0], last_key[1], last_key[2])
                unique_keys += 1
                last_key = key
                best_rec = rec
                best_rank = _rank(rec)
            else:
                r = _rank(rec)
                if r > best_rank:
                    best_rec, best_rank = rec, r
        if last_key is not None:
            emit_best(fout, last_key, best_rec)
            if (last_key[0], last_key[1], last_key[2]) != last_interval:
                unique_intervals.add((last_key[0], last_key[1], last_key[2]))
    os.replace(tmp_gz, out_path)
    os.unlink(tmp_sorted)
    try:
        tmp_root.rmdir()
    except OSError:
        pass
    return {
        "genome_key": gkey,
        "old_rows": old_rows,
        "unique_coords": unique_keys,
        "unique_intervals": len(unique_intervals),
        "reusable_coords": unique_keys,
        "status_counts": ";".join(f"{k}:{v}" for k, v in sorted(status_counts.items())),
        "cache": str(out_path),
    }


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--genome-key", nargs="*", default=None)
    ap.add_argument("--old-out", default=str(OLD_OUT))
    ap.add_argument("--sort-threads", type=int, default=4)
    args = ap.parse_args()
    old_out = Path(args.old_out).expanduser()
    if not old_out.is_dir():
        raise SystemExit(f"old annotated dir not found: {old_out} (use --old-out)")
    ensure_dirs()
    reuse_dir = WORK / "reuse"
    reuse_dir.mkdir(parents=True, exist_ok=True)
    tmp_root = WORK / "tmp_old"
    tmp_root.mkdir(parents=True, exist_ok=True)
    refmap = load_reference_map()
    keys = args.genome_key or sorted(refmap.keys())
    rows = []
    for gkey in keys:
        old_path = old_out / f"{gkey}_annotated.tsv.gz"
        print(f"[11] extract {gkey} from {old_path}", flush=True)
        st = extract_one(gkey, old_path, reuse_dir, tmp_root, sort_threads=args.sort_threads)
        print(
            f"[11] {gkey}: old_rows={st['old_rows']:,} unique_coords={st['unique_coords']:,} "
            f"unique_intervals={st.get('unique_intervals', 0):,} status={st['status_counts']}",
            flush=True,
        )
        rows.append(st)

    summary = OUT / "old_annotation_reuse_stats.tsv"
    summary.parent.mkdir(parents=True, exist_ok=True)
    with open(summary, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["genome_key", "old_rows", "unique_coords", "unique_intervals", "reusable_coords", "status_counts"])
        for st in rows:
            w.writerow([
                st["genome_key"], st["old_rows"], st["unique_coords"],
                st.get("unique_intervals", 0), st["reusable_coords"], st["status_counts"],
            ])
    print(f"[11] wrote {summary}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
