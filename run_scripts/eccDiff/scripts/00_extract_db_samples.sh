#!/usr/bin/env bash
# 从 eccDatabase 归一化表中抽取 8 个水稻自测样本（ecc-ct/dt4-L/R1-2）
# 输出: <data>/raw/{CE2,CF,FC}.tsv（cmnode: work/data/raw；本地: 02 萃取/eccDiff/data/raw）
# （0-based half-open，support 为原生支持 reads）
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
if [ -d "$HERE/../work/data" ] && [ -d "$HERE/../out/results" ]; then
  DATA="$(cd "$HERE/../work/data" && pwd)"
  DB="$(cd "$HERE/../../eccDatabase/in" && pwd)"
else
  DATA="${ECCDIFF_ROOT:-/home/siyangming/PlanteccDNADB/eccDiff}/work/data"
  DB="${ECCDB_ROOT:-/home/siyangming/PlanteccDNADB/eccDatabase}/in"
fi
OUT="$DATA/raw"
mkdir -p "$OUT"

SP='Oryza sativa'
SAMP='^ecc-(ct|dt4)-[LR][12]$'

echo "[00] extract CIRCexplorer2 ..."
gzip -dc "$DB/CIRCexplorer2/CIRCexplorer2.tsv.gz" \
  | awk -F'\t' -v OFS='\t' -v sp="$SP" -v re="$SAMP" \
      'NR==1{print "chrom","start","end","sample","support"} $1==sp && $2 ~ re {print $4,$5,$6,$2,$7}' \
  > "$OUT/CE2.tsv"

echo "[00] extract CircleFinder ..."
gzip -dc "$DB/CircleFinder/CircleFinder.tsv.gz" \
  | awk -F'\t' -v OFS='\t' -v sp="$SP" -v re="$SAMP" \
      'NR==1{print "chrom","start","end","sample","support"} $1==sp && $2 ~ re {print $4,$5,$6,$2,$7}' \
  > "$OUT/CF.tsv"

echo "[00] extract find_circ ..."
gzip -dc "$DB/find_circ/find_circ.tsv.gz" \
  | awk -F'\t' -v OFS='\t' -v sp="$SP" -v re="$SAMP" \
      'NR==1{print "chrom","start","end","sample","support","strand"} $1==sp && $2 ~ re && $4=="circular" {print $5,$6,$7,$2,$9,$10}' \
  > "$OUT/FC.tsv"

for f in CE2 CF FC; do
  printf "  %s: %s rows\n" "$f" "$(($(wc -l < "$OUT/$f.tsv") - 1))"
done
echo "[00] DONE -> $OUT"
