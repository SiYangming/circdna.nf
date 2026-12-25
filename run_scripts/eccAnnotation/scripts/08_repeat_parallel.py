#!/usr/bin/env python3
"""Per-chromosome parallel repeat-class assignment for very dense genomes.

The single-stream 04b approach explodes on Oryza (14B+ intersect lines, 300 GB
RSS, >1 day). This script splits the BED by chromosome, runs bedtools intersect
in parallel, and records per-locus RepeatMasker class/family (GFF Note=) instead
of raw motif names, keeping memory bounded.

Outputs (same formats 04b produces):
  work/repeats/{key}.uid_classes.tsv.gz        uid, repeat_classes, n_classes
  out/repeat_class_taxonomy_summary.tsv        genome_key, te_class, n_overlaps, n_loci
and optionally joins repeat_classes / n_repeat_classes into the annotated table.
"""
from __future__ import annotations

import argparse
import gzip
import os
import re
import subprocess
import sys
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path
from urllib.parse import unquote

NOTE_RE = re.compile(r"Note=([^;\s]*)")
MOTIF_RE = re.compile(r"Motif=([^;\s]+)")
NAME_RE = re.compile(r"(?:class|family|rpt_family|Name)=([^;\s]+)", re.I)
CLASS_FORM = re.compile(r"[A-Za-z][A-Za-z0-9_]*(\/[A-Za-z0-9_]+)?")

ECC_ENV_DIR = Path(os.environ.get("ECC_ENV_DIR", str(Path.home() / "miniforge3" / "envs" / "eccAnnotation")))
BEDTOOLS = os.environ.get("BEDTOOLS", str(ECC_ENV_DIR / "bin" / "bedtools"))
ECC_BIN = str(Path(BEDTOOLS).resolve().parent)


def norm_class(raw: str) -> str:
    """Keep standard class/family; normalise free-text Plant Repeat DB notes."""
    t = unquote(raw or "").strip()
    if not t:
        return "unknown"
    if CLASS_FORM.fullmatch(t):
        return t
    low = t.lower()
    if "gypsy" in low or "ty3" in low:
        return "LTR/Gypsy"
    if "copia" in low or "ty1" in low:
        return "LTR/Copia"
    if "retrotransposon" in low or "ltr" in low:
        return "LTR/other"
    if "mite" in low:
        return "DNA/MITE"
    if "helitron" in low:
        return "RC/Helitron"
    if "transposon" in low:
        return "DNA/other"
    if "telomere" in low:
        return "Telomere"
    if "centromere" in low:
        return "Centromere"
    if "repetitive" in low or "repeat" in low:
        return "Unclassified"
    return "Other"


def attr_class(attrs: str) -> str:
    note = ""
    name = ""
    for part in attrs.split(";"):
        if part.startswith("Note="):
            note = part[5:]
        elif part.startswith("Name=") and not name:
            name = part[5:]
    return norm_class(note or name)


def te_class(attrs: str) -> str:
    m = NOTE_RE.search(attrs)
    if m and m.group(1):
        return m.group(1)
    m = MOTIF_RE.search(attrs)
    if m:
        name = m.group(1)
        return name.split("#", 1)[1] if "#" in name else name
    m = NAME_RE.search(attrs)
    return m.group(1) if m else "unknown"


def rm_to_bed4(rm_gz: str, out_bed: Path) -> Path:
    """Reduce RepeatMasker GFF3 to BED4 (chrom, start0, end, class) for fast intersect."""
    if out_bed.exists() and out_bed.stat().st_size > 0:
        return out_bed
    tmp = out_bed.with_suffix(".tmp")
    with gzip.open(rm_gz, "rt") as fh, open(tmp, "w") as out:
        for line in fh:
            if line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            if len(f) < 9:
                continue
            attrs = f[8]
            cls = attr_class(attrs)
            try:
                start0 = int(f[3]) - 1
                end = int(f[4])
            except ValueError:
                continue
            out.write(f"{f[0]}\t{start0}\t{end}\t{cls}\n")
    tmp.replace(out_bed)
    return out_bed


def run_chunk(job: tuple[str, str, str]) -> tuple[str, dict[str, int], str]:
    """Return (chunk_id, class overlap counts, path of per-uid class file)."""
    bed, rm_bed, out_dir = job
    bed_path = Path(bed)
    chunk_id = bed_path.stem
    env = os.environ.copy()
    env["PATH"] = f"{ECC_BIN}:{env.get('PATH', '')}"
    env["LD_LIBRARY_PATH"] = f"{ECC_BIN.replace('/bin', '/lib')}:{env.get('LD_LIBRARY_PATH', '')}"

    cmd = f'"{BEDTOOLS}" intersect -wa -wb -a "{bed}" -b "{rm_bed}"'
    proc = subprocess.Popen(["bash", "-lc", cmd], stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, text=True, bufsize=1 << 20, env=env)

    class_ctr: Counter[str] = Counter()
    uid_classes: dict[str, set[str]] = {}
    n_lines = 0
    assert proc.stdout is not None
    for line in proc.stdout:
        n_lines += 1
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 8:
            continue
        uid = parts[3]
        cls = parts[-1]
        class_ctr[cls] += 1
        s = uid_classes.get(uid)
        if s is None:
            uid_classes[uid] = {cls}
        elif cls in s or len(s) < 20:
            s.add(cls)
        if n_lines % 200_000_000 == 0:
            print(f"[04c] {chunk_id} lines={n_lines:,} uids={len(uid_classes):,}", flush=True)

    stderr = proc.stderr.read() if proc.stderr else ""
    rc = proc.wait()
    if rc != 0:
        print(stderr[:2000], file=sys.stderr)
        raise SystemExit(f"bedtools failed rc={rc} for {chunk_id}")

    out_path = Path(out_dir) / f"{chunk_id}.uid_classes.tsv"
    with open(out_path, "w") as fh:
        for uid, classes in uid_classes.items():
            ordered = sorted(classes)
            fh.write(f"{uid}\t{';'.join(ordered)}\t{len(ordered)}\n")
    print(f"[04c] {chunk_id} done lines={n_lines:,} uids={len(uid_classes):,}", flush=True)
    return chunk_id, dict(class_ctr), str(out_path)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--genome-key", required=True)
    ap.add_argument("--bed", required=True)
    ap.add_argument("--rm", required=True)
    ap.add_argument("--work", required=True, help="directory for chunk files")
    ap.add_argument("--uid-out", required=True)
    ap.add_argument("--taxonomy", required=True)
    ap.add_argument("--jobs", type=int, default=6)
    ap.add_argument("--min-lines", type=int, default=50_000_000,
                    help="split chromosomes further if a chunk is huge")
    args = ap.parse_args()

    work = Path(args.work).resolve()
    work.mkdir(parents=True, exist_ok=True)
    gkey = args.genome_key

    rm_bed = rm_to_bed4(args.rm, work / f"{gkey}.rm.bed4").resolve()
    print(f"[04c] {gkey}: RM BED4 -> {rm_bed} ({rm_bed.stat().st_size/1e6:.1f} MB)", flush=True)

    # ---- split BED into balanced chunks (round-robin, order irrelevant) ----
    n_chunks = max(1, args.jobs * 2)
    handles = [open(work / f"{gkey}.chunk{i}.bed", "w") for i in range(n_chunks)]
    total = 0
    try:
        with open(args.bed) as fh:
            for i, line in enumerate(fh):
                handles[i % n_chunks].write(line)
                total += 1
    finally:
        for fh in handles:
            fh.close()

    chunks = [str(p.resolve()) for p in sorted(work.glob(f"{gkey}.chunk*.bed"))]
    print(f"[04c] {gkey}: {total:,} loci -> {len(chunks)} chunks, jobs={args.jobs}", flush=True)

    class_ctr: Counter[str] = Counter()
    uid_files = []
    with ProcessPoolExecutor(max_workers=args.jobs) as ex:
        futs = [ex.submit(run_chunk, (c, str(rm_bed), str(work))) for c in chunks]
        for fut in as_completed(futs):
            _, ctr, path = fut.result()
            class_ctr.update(ctr)
            uid_files.append(path)

    # ---- merge per-uid class files (same uid may appear in several chunks) ----
    merged: dict[str, set[str]] = {}
    for path in uid_files:
        with open(path) as fh:
            for line in fh:
                uid, classes, _ = line.rstrip("\n").split("\t")
                s = merged.get(uid)
                if s is None:
                    merged[uid] = set(classes.split(";"))
                else:
                    s.update(classes.split(";"))
    print(f"[04c] {gkey}: merged uids={len(merged):,}", flush=True)

    uid_out = Path(args.uid_out)
    uid_out.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(uid_out, "wt") as fh:
        fh.write("uid\trepeat_classes\tn_classes\n")
        for uid, classes in merged.items():
            ordered = sorted(classes)
            fh.write(f"{uid}\t{';'.join(ordered)}\t{len(ordered)}\n")

    loci_ctr: Counter[str] = Counter()
    for classes in merged.values():
        for cls in classes:
            loci_ctr[cls] += 1

    tax = Path(args.taxonomy)
    existing = []
    if tax.exists():
        with open(tax) as fh:
            header = fh.readline()
            for line in fh:
                if not line.startswith(gkey + "\t"):
                    existing.append(line)
    else:
        header = "genome_key\tte_class\tn_overlaps\tn_loci\n"
    with open(tax, "w") as fh:
        fh.write(header if header.endswith("\n") else header + "\n")
        fh.writelines(existing)
        for cls, n in sorted(class_ctr.items(), key=lambda x: -x[1]):
            fh.write(f"{gkey}\t{cls}\t{n}\t{loci_ctr.get(cls, 0)}\n")

    for path in uid_files:
        Path(path).unlink(missing_ok=True)
    for c in chunks:
        Path(c).unlink(missing_ok=True)
    print(f"[04c] {gkey}: wrote {uid_out} and {tax}", flush=True)


if __name__ == "__main__":
    main()
