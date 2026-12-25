#!/usr/bin/env bash
# 16_make_matrix_1k.sh -- 四物种合并 profile 图用的 computeMatrix：
# 与 eccDatabase/figures/breakpoint_support 同尺度（±1 kb、20 bp bin、起始/终止断点）。
# 输出 work/matrix/{genome_key}_{start,end}_all_1k.{gz,tab.gz}
set -euo pipefail
source /home/siyangming/miniforge3/etc/profile.d/conda.sh
conda activate eccATAC

ROOT="${ECCATAC_ROOT:-/home/siyangming/PlanteccDNADB/eccATAC}"
cd "${ROOT}"
KEYS=("$@")
if [[ ${#KEYS[@]} -eq 0 ]]; then
  KEYS=(Arabidopsis_thaliana Solanum_lycopersicum Triticum_aestivum Oryza_sativa)
fi

mkdir -p work/matrix
for k in "${KEYS[@]}"; do
  mapfile -t BWS < <(awk -F'\t' -v k="${k}" '$1==k{print $4}' config/atac_samples.tsv)
  echo "[16m] ${k}: ${#BWS[@]} bigWigs"
  for ref in start end; do
    reg="work/points/${k}_${ref}_sub10000.bed"
    out="work/matrix/${k}_${ref}_all_1k"
    computeMatrix reference-point --referencePoint center \
      -S "${BWS[@]}" -R "${reg}" \
      -b 1000 -a 1000 --binSize 20 --sortRegions no --missingDataAsZero \
      --numberOfProcessors 8 \
      -o "${out}.gz" --outFileNameMatrix "${out}.tab" > /dev/null
    gzip -f "${out}.tab"
    echo "[16m] ${k} ${ref} -> ${out}.gz"
  done
done
echo "[16m] done"
