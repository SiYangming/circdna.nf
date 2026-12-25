#!/usr/bin/env bash
# 05_run_deseq2.sh —— 用 DESeq2 对 CE2/CF/DB support 矩阵做差异分析
# cmnode 无 DESeq2 环境时可设置 R_BIN 指向含 DESeq2 的 Rscript；默认使用本机 Rscript
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
if [ -d "$HERE/../work/data" ] && [ -d "$HERE/../out/results" ]; then
  DATA="$(cd "$HERE/../work/data" && pwd)"
  RES="$(cd "$HERE/../out/results" && pwd)"
  STAGE="${ECCDIFF_STAGE:-$DATA/_deseq2_stage}/deseq2"
else
  ROOT="${ECCDIFF_ROOT:-/home/siyangming/PlanteccDNADB/eccDiff}"
  DATA="$ROOT/work/data"
  RES="$ROOT/out/results"
  STAGE="${ECCDIFF_STAGE:-$ROOT/work/_eccDiff_stage}/deseq2"
fi
R_BIN="${R_BIN:-Rscript}"
NEW="$DATA/new"
OUT="$RES/differential/deseq2_new"
mkdir -p "$OUT"

for ENG in CE2 CF DB; do
  echo "[05] $ENG"
  mkdir -p "$STAGE/$ENG/out"
  cp -a "$NEW/$ENG/support_matrix.tsv" "$NEW/$ENG/region_table.tsv" "$STAGE/$ENG/"
  "$R_BIN" "$HERE/04_deseq2_new.R" "$STAGE/$ENG" "$ENG" "$STAGE/$ENG/out" 2>&1 | sed "s/^/    /"
  cp -a "$STAGE/$ENG/out/"* "$OUT/"
done

echo "[05] results -> $OUT"
ls -1 "$OUT" | head -20
