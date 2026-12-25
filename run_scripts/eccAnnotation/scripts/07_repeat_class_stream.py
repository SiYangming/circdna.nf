#!/usr/bin/env python3
"""Stream bedtools intersect to repeat-class summary + per-uid class detail (no wb.tsv)."""
from __future__ import annotations

import argparse
import csv
import gzip
import os
import re
import subprocess
import sys
from collections import Counter, defaultdict
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from lib_anno import BEDTOOLS, ECC_ENV_DIR, OUT, ROOT, WORK, load_reference_map

ECC_BIN = str(Path(BEDTOOLS).resolve().parent)
MOTIF_RE = re.compile(r"Motif=([^;\s]+)")
NAME_RE = re.compile(r"(?:class|family|rpt_family|Name)=([^;\s]+)", re.I)
NOTE_RE = re.compile(r"Note=([^;\s]*)")


def extract_class(attrs: str) -> str:
    m = MOTIF_RE.search(attrs)
    if m:
        name = m.group(1)
        return name.split("#", 1)[1] if "#" in name else name
    m2 = NAME_RE.search(attrs)
    if m2:
        return m2.group(1)
    return "unknown"


def extract_te_class(attrs: str) -> str:
    """RepeatMasker class/family, taken from Note= (e.g. LTR/Gypsy, Simple_repeat)."""
    m = NOTE_RE.search(attrs)
    if m and m.group(1):
        return m.group(1)
    return extract_class(attrs)


def _write_taxonomy(gkey: str, te_ctr: Counter, te_loci: Counter | None):
    path = OUT / "repeat_class_taxonomy_summary.tsv"
    existing = []
    if path.exists():
        with open(path) as fh:
            header = fh.readline()
            for line in fh:
                if not line.startswith(gkey + "\t"):
                    existing.append(line)
    else:
        header = "genome_key\tte_class\tn_overlaps\tn_loci\n"

    with open(path, "w") as fh:
        fh.write(header if header.endswith("\n") else header + "\n")
        fh.writelines(existing)
        for klass, n in sorted(te_ctr.items(), key=lambda x: -x[1]):
            n_loci = te_loci.get(klass, "NA") if te_loci is not None else "NA"
            fh.write(f"{gkey}\t{klass}\t{n}\t{n_loci}\n")


def run_stream(gkey: str, bed: Path, rm_gff: Path, write_uid_detail: bool = True,
               write_te_detail: bool = True):
    env = os.environ.copy()
    env["PATH"] = f"{ECC_BIN}:{env.get('PATH', '')}"
    env["LD_LIBRARY_PATH"] = f"{str(ECC_ENV_DIR)}/lib:{env.get('LD_LIBRARY_PATH', '')}"

    if str(rm_gff).endswith(".gz"):
        # bedtools reads via zcat pipe
        cmd = (
            f'set -o pipefail; gzip -dc "{rm_gff}" | '
            f'"{BEDTOOLS}" intersect -wa -wb -a "{bed}" -b stdin'
        )
    else:
        cmd = f'"{BEDTOOLS}" intersect -wa -wb -a "{bed}" -b "{rm_gff}"'

    print(f"[04b] streaming {gkey}", flush=True)
    proc = subprocess.Popen(
        ["bash", "-lc", cmd],
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        env=env,
        text=True,
        bufsize=1 << 20,
    )

    class_ctr: Counter[str] = Counter()
    uid_classes: dict[str, set[str]] | None = defaultdict(set) if write_uid_detail else None
    te_ctr: Counter[str] = Counter()
    te_index: dict[str, int] = {}
    uid_te: dict[str, int] | None = {} if write_te_detail else None
    n_lines = 0

    assert proc.stdout is not None
    for line in proc.stdout:
        n_lines += 1
        parts = line.rstrip("\n").split("\t")
        # BED6 + GFF9 = 15 cols; attrs last
        if len(parts) < 13:
            continue
        uid = parts[3]
        attrs = parts[-1]
        klass = extract_class(attrs)
        class_ctr[klass] += 1
        if uid_classes is not None:
            uid_classes[uid].add(klass)
        te_class = extract_te_class(attrs)
        te_ctr[te_class] += 1
        if uid_te is not None:
            bit = te_index.get(te_class)
            if bit is None:
                bit = len(te_index)
                te_index[te_class] = bit
            uid_te[uid] = uid_te.get(uid, 0) | (1 << bit)
        if n_lines % 5_000_000 == 0:
            print(f"[04b] {gkey} lines={n_lines} classes={len(class_ctr)} "
                  f"te_classes={len(te_ctr)} uids={len(uid_classes) if uid_classes else 0}", flush=True)

    stderr = proc.stderr.read() if proc.stderr else ""
    rc = proc.wait()
    if rc != 0:
        print(stderr[:2000], file=sys.stderr)
        raise SystemExit(f"bedtools failed rc={rc} for {gkey}")

    # write/replace summary rows for this genome
    summary = OUT / "repeat_class_summary.tsv"
    existing = []
    if summary.exists():
        with open(summary) as fh:
            header = fh.readline()
            for line in fh:
                if not line.startswith(gkey + "\t"):
                    existing.append(line)
    else:
        header = "genome_key\trepeat_class\tn_overlaps\n"

    with open(summary, "w") as fh:
        fh.write(header if header.endswith("\n") else header + "\n")
        fh.writelines(existing)
        for klass, n in sorted(class_ctr.items(), key=lambda x: -x[1]):
            fh.write(f"{gkey}\t{klass}\t{n}\n")

    detail_path = None
    if uid_classes is not None:
        detail_path = WORK / "repeats" / f"{gkey}.uid_classes.tsv.gz"
        with gzip.open(detail_path, "wt") as fh:
            fh.write("uid\trepeat_classes\tn_classes\n")
            for uid, classes in uid_classes.items():
                ordered = sorted(classes)
                fh.write(f"{uid}\t{';'.join(ordered)}\t{len(ordered)}\n")

    # ---- RepeatMasker class/family (Note=) taxonomy ----
    te_names = [k for k, _ in sorted(te_index.items(), key=lambda x: x[1])]
    te_loci: Counter | None = None
    te_detail = None
    if uid_te is not None:
        te_loci = Counter()
        for mask in uid_te.values():
            m, i = mask, 0
            while m:
                if m & 1:
                    te_loci[te_names[i]] += 1
                m >>= 1
                i += 1
        te_detail = WORK / "repeats" / f"{gkey}.uid_te_classes.tsv.gz"
        with gzip.open(te_detail, "wt") as fh:
            fh.write("uid\tte_classes\tn_classes\n")
            for uid, mask in uid_te.items():
                classes = [te_names[i] for i in range(len(te_names)) if (mask >> i) & 1]
                fh.write(f"{uid}\t{';'.join(classes)}\t{len(classes)}\n")
    _write_taxonomy(gkey, te_ctr, te_loci)

    print(
        f"[04b] {gkey} done overlaps={n_lines} classes={len(class_ctr)} "
        f"te_classes={len(te_ctr)} uids_with_class={len(uid_classes) if uid_classes else 0} "
        f"detail={detail_path} te_detail={te_detail}",
        flush=True,
    )
    return class_ctr, detail_path, te_detail


def annotate_with_classes(gkey: str, detail_path: Path):
    """Add repeat_classes / n_repeat_classes onto out/{gkey}_annotated.tsv.gz."""
    ann = OUT / f"{gkey}_annotated.tsv.gz"
    if not ann.exists() or not detail_path.exists():
        print(f"[04b] skip annotate join for {gkey}")
        return

    uid_map = {}
    with gzip.open(detail_path, "rt") as fh:
        r = csv.DictReader(fh, delimiter="\t")
        for row in r:
            uid_map[row["uid"]] = (row["repeat_classes"], row["n_classes"])

    tmp = ann.with_suffix(ann.suffix + ".tmp")
    n_hit = 0
    with gzip.open(ann, "rt") as inf, gzip.open(tmp, "wt", newline="", compresslevel=3) as outf:
        reader = csv.DictReader(inf, delimiter="\t")
        fieldnames = list(reader.fieldnames or [])
        for col in ("repeat_classes", "n_repeat_classes"):
            if col not in fieldnames:
                fieldnames.append(col)
        w = csv.DictWriter(outf, fieldnames=fieldnames, delimiter="\t", lineterminator="\n", extrasaction="ignore")
        w.writeheader()
        for row in reader:
            uid = row.get("uid", "")
            if uid in uid_map:
                row["repeat_classes"], row["n_repeat_classes"] = uid_map[uid]
                n_hit += 1
            else:
                row["repeat_classes"] = ""
                row["n_repeat_classes"] = "0" if row.get("repeat_hit") == "1" else ("NA" if row.get("repeat_hit") == "NA" else "0")
            w.writerow(row)
    tmp.replace(ann)
    print(f"[04b] joined classes into {ann} matched_uids={n_hit}", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genome-key", nargs="+", required=True)
    ap.add_argument("--no-uid-detail", action="store_true")
    ap.add_argument("--no-te-detail", action="store_true",
                    help="skip per-uid TE class detail (taxonomy summary still written)")
    ap.add_argument("--join-annotated", action="store_true", help="add columns to annotated tsv.gz")
    ap.add_argument("--join-only", action="store_true", help="reuse existing uid_classes detail, only join into annotated tsv.gz")
    args = ap.parse_args()

    refmap = load_reference_map()
    for gkey in args.genome_key:
        row = refmap.get(gkey)
        if not row or row.get("run_repeat") != "1":
            print(f"[04b] skip {gkey}")
            continue
        if args.join_only:
            detail = WORK / "repeats" / f"{gkey}.uid_classes.tsv.gz"
            if detail.exists():
                annotate_with_classes(gkey, detail)
            else:
                print(f"[04b] missing uid_classes for {gkey}: {detail}")
            continue
        rm = (row.get("repeat_gff") or "").strip()
        bed = WORK / "refs" / gkey / "peaks_for_rm.bed"
        if not rm or not bed.exists():
            print(f"[04b] missing rm/bed for {gkey}")
            continue
        _, detail, _ = run_stream(gkey, bed, Path(rm),
                                  write_uid_detail=not args.no_uid_detail,
                                  write_te_detail=not args.no_te_detail)
        if args.join_annotated and detail:
            annotate_with_classes(gkey, detail)


if __name__ == "__main__":
    main()
