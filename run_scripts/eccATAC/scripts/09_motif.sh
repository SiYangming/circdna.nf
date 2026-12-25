#!/usr/bin/env bash
# 06_motif.sh -- HOMER de novo motif enrichment on breakpoint subsamples.
# Known-motif scanning is skipped (-noknown): HOMER 4.11's known scan with its
# default 50k background is impractically slow here, while the de novo result
# already provides the top motif and its P value.
set -euo pipefail
source /home/siyangming/miniforge3/etc/profile.d/conda.sh
conda activate eccATAC

ROOT="${ECCATAC_ROOT:-/home/siyangming/PlanteccDNADB/eccATAC}"
cd "${ROOT}"
KEYS=("$@")
if [[ ${#KEYS[@]} -eq 0 ]]; then
  KEYS=(Arabidopsis_thaliana Solanum_lycopersicum Triticum_aestivum Oryza_sativa)
fi
MIN_N=1000
MOTIF_N="${MOTIF_N:-5000}"

mkdir -p work/homer work/refs

for k in "${KEYS[@]}"; do
  fasta_gz=$(awk -F'\t' -v k="${k}" '$1==k{print $5}' config/species_map.tsv)
  fasta="work/refs/${k}.fa"
  if [[ ! -s "${fasta}" ]]; then
    echo "[06] ${k}: decompressing ${fasta_gz}"
    zcat "${fasta_gz}" > "${fasta}.tmp" && mv "${fasta}.tmp" "${fasta}"
  fi
  : > "work/homer/${k}_top_motif.tsv"
  printf "genome_key\tecc_class\tmotif_top\n" >> "work/homer/${k}_top_motif.tsv"

  # species-level motif: one run on the "all" breakpoint subsample
  sub="work/subsample/${k}_all.bed"
  [[ -s "${sub}" ]] || { echo "[06] ${k}: no all subsample, skipped"; continue; }
  n=$(wc -l < "${sub}")
  outdir="work/homer/${k}/all"
  mkdir -p "${outdir}"
  if [[ "${n}" -gt "${MOTIF_N}" ]]; then
    cut -f1-6 "${sub}" | bedtools sample -i stdin -n "${MOTIF_N}" -seed 42 > "${outdir}/input.bed"
  else
    cut -f1-6 "${sub}" > "${outdir}/input.bed"
  fi
  n_in=$(wc -l < "${outdir}/input.bed")
  echo "[06] ${k}: findMotifsGenome n=${n_in}"
  findMotifsGenome.pl "${outdir}/input.bed" "${fasta}" "${outdir}" \
    -size 500 -mask -p 8 -noknown > "${outdir}/homer.log" 2>&1
  best=$(grep -m1 -E "Round 1:" "${outdir}/homer.log" \
         | awk '{print $4}' || true)
  pv=$(grep -m1 -E "Round 1:" "${outdir}/homer.log" \
       | grep -oE "P:[^,)]*" | head -1 || true)
  if [[ -n "${best}" ]]; then
    best="${best} (${pv})"
    printf "%s\tall\t%s\n" "${k}" "${best}" >> "work/homer/${k}_top_motif.tsv"
    echo "[06] ${k}: ${best}"
  else
    echo "[06] ${k}: no de novo motif"
  fi
done
echo "[06] done"
