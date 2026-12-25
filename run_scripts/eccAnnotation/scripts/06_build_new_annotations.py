#!/usr/bin/env python3
"""Build uid-keyed new annotation cache for missing-locus BEDs.

Combines HOMER, repeat hits/classes and GTF feature output into
WORK/new_annotations/{genome_key}.uid_annotations.tsv.gz.
"""
from __future__ import annotations

import argparse
import csv
import gzip
import sys
from collections import defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lib_anno import (
    CACHE_COLS,
    GTF_COLS,
    HOMER_COLS,
    OUT,
    WORK,
    ensure_dirs,
    load_reference_map,
)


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
            if len(pid) > 1 and pid[0] == "u" and pid[1:].isdigit():
                pid = pid[1:]
            out[pid] = {k: (row.get(k) or "").strip() for k in HOMER_COLS}
    return out


def load_repeat(gkey: str, run_repeat: bool):
    if not run_repeat:
        return None, {}
    p = WORK / "repeats" / f"{gkey}.uid_hit.txt"
    hits = set()
    if p.exists():
        with open(p) as fh:
            hits = {line.strip() for line in fh if line.strip()}
    classes = {}
    cp = WORK / "repeats" / f"{gkey}.uid_classes.tsv.gz"
    if cp.exists():
        with gzip.open(cp, "rt") as fh:
            for row in csv.DictReader(fh, delimiter="\t"):
                classes[row["uid"]] = (row.get("repeat_classes", ""), row.get("n_classes", "0"))
    return hits, classes


def iter_feature_rows(path: Path):
    if not path.exists():
        return None
    fh = gzip.open(path, "rt")
    header = fh.readline().rstrip("\n").split("\t")
    if header[0] != "uid":
        fh.close()
        return None

    def gen():
        for line in fh:
            p = line.rstrip("\n").split("\t")
            if len(p) < 1 + len(GTF_COLS):
                p += [""] * (1 + len(GTF_COLS) - len(p))
            yield p[0], p[1:1 + len(GTF_COLS)]
        fh.close()

    return gen()


def iter_missing(path: Path):
    with gzip.open(path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
        idx = {c: i for i, c in enumerate(header)}
        for line in fh:
            p = line.rstrip("\n").split("\t")
            yield p[idx["uid"]], p[idx["chrom"]], p[idx["start"]], p[idx["end"]], p[idx["strand"]]


def process_genome(gkey: str, refmap: dict):
    miss_path = WORK / "missing" / f"{gkey}.tsv.gz"
    bed_path = WORK / "beds" / f"{gkey}.bed"
    if not bed_path.exists() or not miss_path.exists():
        return None
    row = refmap.get(gkey, {})
    run_homer = row.get("run_homer") == "1"
    run_repeat = row.get("run_repeat") == "1"
    rm = (row.get("repeat_gff") or "").strip()
    if rm in ("", "NA", "—", "-"):
        run_repeat = False

    homer = load_homer(WORK / "homer" / f"{gkey}.txt") if run_homer else {}
    hits, classes = load_repeat(gkey, run_repeat)
    feat_path = WORK / "gtf_features" / f"{gkey}.uid_features.tsv.gz"
    feat_iter = iter_feature_rows(feat_path)
    zero_gtf = []
    for c in GTF_COLS:
        if c.startswith("GTF_ov_"):
            zero_gtf.append("0")
        else:
            zero_gtf.append("NA")

    out_dir = WORK / "new_annotations"
    out_dir.mkdir(parents=True, exist_ok=True)
    out_path = out_dir / f"{gkey}.uid_annotations.tsv.gz"
    tmp = out_path.with_suffix(out_path.suffix + f".tmp.{__import__('os').getpid()}")
    st = defaultdict(int)
    with gzip.open(tmp, "wt", compresslevel=3) as fout:
        fout.write("\t".join(["uid", "chrom", "start", "end", "strand"] + CACHE_COLS) + "\n")
        for uid, chrom, start, end, strand in iter_missing(miss_path):
            st["n_rows"] += 1
            h = homer.get(uid, {})
            if h and (h.get("Annotation") or "").strip():
                st["n_homer"] += 1
            if run_repeat:
                if uid in hits:
                    rep_hit = "1"
                    st["n_repeat_hit"] += 1
                    rep_cls, rep_n = classes.get(uid, ("", "0"))
                else:
                    rep_hit, rep_cls, rep_n = "0", "", "0"
            else:
                rep_hit, rep_cls, rep_n = "NA", "NA", "NA"
            gt = zero_gtf
            if feat_iter is not None:
                try:
                    fuid, gt = next(feat_iter)
                    if fuid != uid:
                        raise SystemExit(f"{gkey}: feature uid mismatch {fuid} != {uid}")
                except StopIteration:
                    gt = zero_gtf
            gtf_main = gt[GTF_COLS.index("GTF_feature_main")]
            if gtf_main not in ("", "NA", "organelle"):
                st["n_gtf"] += 1
            vals = [h.get(c, "") for c in HOMER_COLS] + [rep_hit, rep_cls, rep_n] + list(gt)
            if (h and h.get("Annotation")) or gtf_main not in ("", "NA"):
                status = "annotated"
                st["n_annotated"] += 1
            else:
                status = "pending_homer" if run_homer else "no_homer"
                st["n_pending"] += 1
            vals.append(status)
            fout.write("\t".join([uid, chrom, str(start), str(end), strand] + vals) + "\n")
    if feat_iter is not None:
        # feature generator closes on exhaustion; ensure closed
        try:
            next(feat_iter)
        except StopIteration:
            pass
    tmp.replace(out_path)
    print(f"[06] {gkey}: {dict(st)} -> {out_path}", flush=True)
    return st


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--genome-key", nargs="*", default=None)
    args = ap.parse_args()
    ensure_dirs()
    refmap = load_reference_map()
    keys = args.genome_key or sorted(p.stem for p in (WORK / "beds").glob("*.bed"))
    rows = []
    for gkey in keys:
        print(f"[06] merge {gkey}", flush=True)
        st = process_genome(gkey, refmap)
        if st:
            rows.append((gkey, st))
    out_summary = OUT / "new_annotation_stats.tsv"
    out_summary.parent.mkdir(parents=True, exist_ok=True)
    with open(out_summary, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(["genome_key", "n_rows", "n_homer", "n_gtf", "n_repeat_hit", "n_annotated", "n_pending"])
        for gkey, st in rows:
            w.writerow([gkey, st["n_rows"], st["n_homer"], st["n_gtf"], st["n_repeat_hit"], st["n_annotated"], st["n_pending"]])
    print(f"[06] wrote {out_summary}", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
