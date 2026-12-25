#!/usr/bin/env bash
# 04_deeptools.sh -- computeMatrix reference-point matrices (no plotting).
set -euo pipefail
source /home/siyangming/miniforge3/etc/profile.d/conda.sh
conda activate eccATAC

ROOT="${ECCATAC_ROOT:-/home/siyangming/PlanteccDNADB/eccATAC}"
cd "${ROOT}"
KEYS=("$@")
if [[ ${#KEYS[@]} -eq 0 ]]; then
  KEYS=(Arabidopsis_thaliana Solanum_lycopersicum Triticum_aestivum Oryza_sativa)
fi
NSUB=10000

mkdir -p work/matrix

for k in "${KEYS[@]}"; do
  mapfile -t BWS < <(awk -F'\t' -v k="${k}" '$1==k{print $4}' config/atac_samples.tsv)
  echo "[04] ${k}: ${#BWS[@]} bigWigs"

  # locus start / end reference points (10k subsample, seed 42)
  for ref in start end; do
    pts="work/points/${k}_${ref}.bed"
    sub="work/points/${k}_${ref}_sub${NSUB}.bed"
    bedtools sample -i "${pts}" -n "${NSUB}" -seed 42 > "${sub}" 2>/dev/null || head -n "${NSUB}" "${pts}" > "${sub}"
  done

  run_matrix () {
    local tag="$1" regions="$2"
    local n; n=$(wc -l < "${regions}")
    if [[ "${n}" -lt 100 ]]; then
      echo "[04] ${k} ${tag}: n=${n} <100, skipped"
      return 0
    fi
    local out="work/matrix/${k}_${tag}"
    computeMatrix reference-point --referencePoint center \
      -S "${BWS[@]}" -R "${regions}" \
      -b 2000 -a 2000 --binSize 50 --sortRegions no --missingDataAsZero \
      --numberOfProcessors 8 \
      -o "${out}.gz" --outFileNameMatrix "${out}.tab" > /dev/null
    gzip -f "${out}.tab"
    echo "[04] ${k} ${tag}: n=${n} -> ${out}.gz"
  }

  for cls in all single_source multi_copy multi_source; do
    f="work/subsample/${k}_${cls}.bed"
    [[ -s "${f}" ]] && run_matrix "bp_${cls}" "${f}"
  done
  run_matrix "start_all" "work/points/${k}_start_sub${NSUB}.bed"
  run_matrix "end_all" "work/points/${k}_end_sub${NSUB}.bed"
done
echo "[04] done"
