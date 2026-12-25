#!/usr/bin/env bash
# 00d_init_cmnode.sh -- cmnode: ATAC symlinks, chrom.sizes, input checks.
set -euo pipefail
source /home/siyangming/miniforge3/etc/profile.d/conda.sh
conda activate eccATAC

ROOT="${ECCATAC_ROOT:-/home/siyangming/PlanteccDNADB/eccATAC}"
cd "${ROOT}"

ATAC_ROOT="/home/siyangming/PlanteccDNADB/ATACseq_results"
mkdir -p in/atac config/chrom_sizes

for sp in arabidopsis rice tomato wheat; do
  ln -sfn "${ATAC_ROOT}/${sp}" "in/atac/${sp}"
  echo "[00d] link in/atac/${sp} -> $(readlink -f "in/atac/${sp}")"
done

# chrom.sizes from the bigWig header (no fasta .fai dependency)
python3 - <<'PY'
import csv, os
import pyBigWig

root = os.getcwd()
with open("config/species_map.tsv") as fh:
    rows = list(csv.DictReader(fh, delimiter="\t"))

for row in rows:
    gk = row["genome_key"]
    bw_dir = row["bigwig_dir"]
    bws = sorted(f for f in os.listdir(bw_dir) if f.endswith(".bigWig"))
    assert bws, f"no bigWig in {bw_dir}"
    bw = pyBigWig.open(os.path.join(bw_dir, bws[0]))
    chroms = bw.chroms()
    out = row["chrom_sizes"]
    with open(out, "w") as fh:
        for c, n in chroms.items():
            fh.write(f"{c}\t{n}\n")
    bw.close()
    print(f"[00d] {gk}: {len(chroms)} chroms, {len(bws)} bigWigs -> {out}")
PY

# validate consensus peaks and sample files
python3 - <<'PY'
import csv, os, sys
import pyBigWig

with open("config/species_map.tsv") as fh:
    smap = {r["genome_key"]: r for r in csv.DictReader(fh, delimiter="\t")}
with open("config/atac_samples.tsv") as fh:
    samples = list(csv.DictReader(fh, delimiter="\t"))

ok = True
for gk, row in smap.items():
    n = sum(1 for s in samples if s["genome_key"] == gk)
    if not os.path.exists(row["consensus_peaks"]):
        print(f"[ERROR] {gk} missing consensus peaks", file=sys.stderr); ok = False
    bw = pyBigWig.open(os.path.join(row["bigwig_dir"],
                       sorted(f for f in os.listdir(row["bigwig_dir"])
                              if f.endswith(".bigWig"))[0]))
    bw_chroms = set(bw.chroms())
    bw.close()
    bed = f"in/ecc_beds/{gk}.bed"
    bed_chroms = set()
    with open(bed) as fh:
        for line in fh:
            bed_chroms.add(line.split("\t", 1)[0])
    missing = bed_chroms - bw_chroms
    if missing:
        print(f"[ERROR] {gk} BED chroms missing in bigWig: {sorted(missing)[:5]}", file=sys.stderr)
        ok = False
    print(f"[00d] {gk}: samples={n}, bed_chroms={len(bed_chroms)}, "
          f"bw_chroms={len(bw_chroms)}, missing={len(missing)}")

for s in samples:
    for col in ("bigwig", "peaks", "insert_stats"):
        if not os.path.exists(s[col]):
            print(f"[ERROR] missing {col}: {s[col]}", file=sys.stderr); ok = False

if not ok:
    sys.exit(1)
print("[00d] validation OK")
PY
