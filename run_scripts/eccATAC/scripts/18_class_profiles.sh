#!/usr/bin/env bash
# 17_class_profiles.sh -- 注释分类断点的 computeMatrix（reference-point ±2 kb）。
# 先跑 17_make_class_points.py 生成 work/bpclass/*.bed，再执行本脚本。
set -euo pipefail
source /home/siyangming/miniforge3/etc/profile.d/conda.sh
conda activate eccATAC

ROOT="${ECCATAC_ROOT:-/home/siyangming/PlanteccDNADB/eccATAC}"
cd "${ROOT}"
KEYS=("$@")
if [[ ${#KEYS[@]} -eq 0 ]]; then
  KEYS=(Arabidopsis_thaliana Solanum_lycopersicum Triticum_aestivum Oryza_sativa)
fi
TAGS=(all promoter_TSS UTR5 exon intron UTR3 TTS Intergenic)

mkdir -p work/matrix
for k in "${KEYS[@]}"; do
  mapfile -t BWS < <(awk -F'\t' -v k="${k}" '$1==k{print $4}' config/atac_samples.tsv)
  echo "[17] ${k}: ${#BWS[@]} bigWigs"
  for tag in "${TAGS[@]}"; do
    f="work/bpclass/${k}_${tag}.bed"
    [[ -s "${f}" ]] || { echo "[17] ${k} ${tag}: no bed, skipped"; continue; }
    n=$(wc -l < "${f}")
    if [[ "${n}" -lt 100 ]]; then
      echo "[17] ${k} ${tag}: n=${n} <100, skipped"
      continue
    fi
    out="work/matrix/${k}_bpc_${tag}"
    computeMatrix reference-point --referencePoint center \
      -S "${BWS[@]}" -R "${f}" \
      -b 2000 -a 2000 --binSize 50 --sortRegions no --missingDataAsZero \
      --numberOfProcessors 8 \
      -o "${out}.gz" --outFileNameMatrix "${out}.tab" > /dev/null
    gzip -f "${out}.tab"
    echo "[17] ${k} ${tag}: n=${n} -> ${out}.gz"
  done
done
echo "[17] done"
