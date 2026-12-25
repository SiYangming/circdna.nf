#!/usr/bin/env bash
# 07_run_deseq2_cmreg.sh —— 在旧 CircleMap 881 区域上，用 CE2/CF support 跑同款 DESeq2
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
if [ -d "$HERE/../work/data" ] && [ -d "$HERE/../out/results" ]; then
  DATA="$(cd "$HERE/../work/data" && pwd)"
  RES="$(cd "$HERE/../out/results" && pwd)"
  STAGE="${ECCDIFF_STAGE:-$DATA/_deseq2_stage}/cmreg"
else
  ROOT="${ECCDIFF_ROOT:-/home/siyangming/PlanteccDNADB/eccDiff}"
  DATA="$ROOT/work/data"
  RES="$ROOT/out/results"
  STAGE="${ECCDIFF_STAGE:-$ROOT/work/_eccDiff_stage}/cmreg"
fi
R_BIN="${R_BIN:-Rscript}"
OUT="$RES/differential/deseq2_cmreg"
mkdir -p "$OUT"

for ENG in CMregCE2 CMregCF; do
  echo "[07] $ENG"
  mkdir -p "$STAGE/$ENG/out"
  cp -a "$RES/differential/cm_region/$ENG/support_matrix.tsv" \
        "$RES/differential/cm_region/$ENG/region_table.tsv" "$STAGE/$ENG/"
  "$R_BIN" "$HERE/04_deseq2_new.R" "$STAGE/$ENG" "$ENG" "$STAGE/$ENG/out" 2>&1 | sed 's/^/    /'
  cp -a "$STAGE/$ENG/out/"* "$OUT/"
done
echo "[07] -> $OUT"
