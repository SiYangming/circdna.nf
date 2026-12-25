#!/usr/bin/env bash
# Run HOMER annotatePeaks.pl per genome_key (smoke then full, chunked for large BEDs).
set -euo pipefail

HERE="$(cd "$(dirname "$0")" && pwd)"
DATA_ROOT="${ECC_DATA_ROOT:-/home/siyangming/PlanteccDNADB/eccAnnotation}"
if [[ ! -d "${DATA_ROOT}" ]]; then DATA_ROOT="$(cd "${HERE}/.." && pwd)"; fi
REF_MAP="${ECC_CONFIG:-${DATA_ROOT}/config}/reference_map.tsv"
WORK="${ECC_WORK_DIR:-${DATA_ROOT}/work}"
OUT="${ECC_OUT_DIR:-${DATA_ROOT}/out}"
ECC_ENV_DIR="${ECC_ENV_DIR:-${HOME}/miniforge3/envs/eccAnnotation}"
export PATH="${ECC_ENV_DIR}/bin:${PATH}"
export LD_LIBRARY_PATH="${ECC_ENV_DIR}/lib:${LD_LIBRARY_PATH:-}"
SMOKE_N="${SMOKE_N:-500}"
CHUNK_LINES="${CHUNK_LINES:-200000}"
JOBS="${JOBS:-4}"

if [[ -x "${HOMER_BIN:-}" ]]; then
  command -v annotatePeaks.pl >/dev/null || export PATH="$(dirname "${HOMER_BIN}"):${PATH}"
fi
command -v annotatePeaks.pl >/dev/null || { echo "annotatePeaks.pl not found (ECC_ENV_DIR=${ECC_ENV_DIR})"; exit 1; }

mkdir -p "${WORK}/homer" "${WORK}/smoke" "${OUT}"

lookup_flag() {
  local gkey="$1"
  awk -F'\t' -v k="$gkey" 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} $h["genome_key"]==k{print $h["gene_flag"]; exit}' "${REF_MAP}"
}

lookup_run() {
  local gkey="$1"
  awk -F'\t' -v k="$gkey" 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} $h["genome_key"]==k{print $h["run_homer"]; exit}' "${REF_MAP}"
}

run_one_bed() {
  local bed="$1" fa="$2" gene="$3" flag="$4" out="$5"
  annotatePeaks.pl "${bed}" "${fa}" ${flag} "${gene}" > "${out}"
}

KEYS=("$@")
if [[ ${#KEYS[@]} -eq 0 ]]; then
  mapfile -t KEYS < <(ls "${WORK}/beds"/*.bed 2>/dev/null | xargs -n1 basename | sed 's/\.bed$//' | sort)
fi

for gkey in "${KEYS[@]}"; do
  run="$(lookup_run "${gkey}")"
  if [[ "${run}" != "1" ]]; then
    echo "[03] skip HOMER ${gkey} (run_homer=${run})"
    continue
  fi
  refdir="${WORK}/refs/${gkey}"
  bed="${refdir}/peaks_homer.bed"
  fa="${refdir}/genome.fa"
  gene="${refdir}/genes.gtf"
  flag="$(lookup_flag "${gkey}")"
  if [[ ! -s "${bed}" || ! -e "${fa}" || ! -s "${gene}" ]]; then
    echo "[03] ERROR missing prepared refs for ${gkey}" >&2
    exit 1
  fi

  smoke_bed="${WORK}/smoke/${gkey}.bed"
  smoke_out="${WORK}/smoke/${gkey}.homer.txt"
  if [[ "${SKIP_SMOKE:-0}" != "1" ]]; then
    head -n "${SMOKE_N}" "${bed}" > "${smoke_bed}"
    echo "[03] smoke ${gkey} n=$(wc -l < "${smoke_bed}")"
    run_one_bed "${smoke_bed}" "${fa}" "${gene}" "${flag}" "${smoke_out}"
    if ! head -n 1 "${smoke_out}" | grep -q "Annotation"; then
      echo "[03] ERROR smoke output lacks Annotation for ${gkey}" >&2
      exit 1
    fi
    if [[ $(wc -l < "${smoke_out}") -lt 2 ]]; then
      echo "[03] ERROR empty smoke annotation for ${gkey}" >&2
      exit 1
    fi
  fi

  nlines=$(wc -l < "${bed}")
  final="${WORK}/homer/${gkey}.txt"
  if [[ "${nlines}" -le "${CHUNK_LINES}" ]]; then
    echo "[03] full ${gkey} lines=${nlines}"
    run_one_bed "${bed}" "${fa}" "${gene}" "${flag}" "${final}"
  else
    echo "[03] chunked ${gkey} lines=${nlines} chunk=${CHUNK_LINES} jobs=${JOBS}"
    chunk_dir="${WORK}/homer/chunks_${gkey}"
    rm -rf "${chunk_dir}"
    mkdir -p "${chunk_dir}"
    split -l "${CHUNK_LINES}" -d -a 4 --additional-suffix=.bed "${bed}" "${chunk_dir}/part_"
    ls "${chunk_dir}"/part_*.bed | sort | xargs -n1 -P "${JOBS}" -I{} bash -c '
      bed="$1"; fa="$2"; gene="$3"; flag="$4"
      out="${bed%.bed}.homer.txt"
      annotatePeaks.pl "$bed" "$fa" $flag "$gene" > "$out"
    ' _ {} "${fa}" "${gene}" "${flag}"
    first=1
    : > "${final}"
    for f in $(ls "${chunk_dir}"/part_*.homer.txt | sort); do
      if [[ "${first}" -eq 1 ]]; then
        cat "${f}" >> "${final}"
        first=0
      else
        tail -n +2 "${f}" >> "${final}"
      fi
    done
  fi
  echo "[03] wrote ${final}"
done
