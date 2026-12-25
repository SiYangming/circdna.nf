#!/usr/bin/env bash
# 01_make_windows.sh -- breakpoint working copies, +-100/250/500/1000 bp windows,
# and 1-bp locus start/end points for computeMatrix.
set -euo pipefail
source /home/siyangming/miniforge3/etc/profile.d/conda.sh
conda activate eccATAC

ROOT="${ECCATAC_ROOT:-/home/siyangming/PlanteccDNADB/eccATAC}"
cd "${ROOT}"
KEYS=("$@")
if [[ ${#KEYS[@]} -eq 0 ]]; then
  KEYS=(Arabidopsis_thaliana Solanum_lycopersicum Triticum_aestivum Oryza_sativa)
fi

for k in "${KEYS[@]}"; do
  bp="in/ecc_breakpoints/${k}.bed"
  sizes="config/chrom_sizes/${k}.sizes"
  [[ -s "${bp}" && -s "${sizes}" ]] || { echo "[ERROR] missing input for ${k}" >&2; exit 1; }

  cp -f "${bp}" "work/breakpoints/${k}.bed"
  n_bp=$(wc -l < "${bp}")
  echo "[01] ${k}: breakpoints=${n_bp}"

  for spec in 100 250 500 1000; do
    out="work/windows/${k}_${spec}.bed"
    bedtools slop -i "${bp}" -g "${sizes}" -b "${spec}" > "${out}"
    echo "[01] ${k}: windows ${spec} bp -> $(wc -l < "${out}")"
  done

  # locus start / end 1-bp points (5th col carries uid in name col 4 already)
  awk 'BEGIN{OFS="\t"}{print $1,$2,$2+1,$4,"0",$6}' "in/ecc_beds/${k}.bed" \
    > "work/points/${k}_start.bed"
  awk 'BEGIN{OFS="\t"}{if($3-1>$2){print $1,$3-1,$3,$4,"0",$6}else{print $1,$2,$2+1,$4,"0",$6}}' \
    "in/ecc_beds/${k}.bed" > "work/points/${k}_end.bed"
  echo "[01] ${k}: points start=$(wc -l < work/points/${k}_start.bed) end=$(wc -l < work/points/${k}_end.bed)"
done
echo "[01] done"
