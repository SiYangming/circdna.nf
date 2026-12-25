#!/usr/bin/env bash
# 03_fetch_old.sh —— 取回旧 eccDNADiff 的矩阵与差异结果（读 cmnode out/results，只读）
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
if [ -d "$HERE/../work/data" ] && [ -d "$HERE/../out/results" ]; then
  DATA="$(cd "$HERE/../work/data" && pwd)"
else
  DATA="${ECCDIFF_ROOT:-/home/siyangming/PlanteccDNADB/eccDiff}/work/data"
fi
OLD="$DATA/old"
mkdir -p "$OLD"/{matrices,differential,DESeq2}
SRC="${OLD_RESULTS_SRC:-${ECCDIFF_ROOT:-/home/siyangming/PlanteccDNADB/eccDiff}/out/results}"

for E in CircleMap CIRCexplorer2 CircleFinder find_circ; do
  mkdir -p "$OLD/matrices/$E"
  for F in region_table.tsv support_matrix.tsv presence_matrix.tsv count_matrix.tsv; do
    rsync -a "$SRC/matrices/$E/$F" "$OLD/matrices/$E/" 2>/dev/null || true
  done
done

rsync -a \
  --include='*_drought.tsv' --include='*_status_crosstab.tsv' \
  --include='*_interaction_tissue_drought.tsv' --include='*_Leaf_vs_Root.tsv' \
  --include='engines_raw_p_one_table.tsv' --exclude='DESeq2/' --exclude='featureCounts/' \
  --exclude='*' \
  "$SRC/differential/" "$OLD/differential/"

rsync -a "$SRC/differential/DESeq2/" "$OLD/DESeq2/" 2>/dev/null || true

echo "[03] old data -> $OLD (src: $SRC)"
find "$OLD" -name '*.tsv' | wc -l
du -sh "$OLD"
