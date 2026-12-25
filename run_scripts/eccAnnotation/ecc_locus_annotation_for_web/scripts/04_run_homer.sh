#!/usr/bin/env bash
# Run HOMER annotatePeaks.pl per genome_key (smoke then full, chunked for large BEDs).
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "${ROOT}"
REF_MAP="${ROOT}/config/reference_map.tsv"
WORK="${ROOT}/work"
OUT="${ROOT}/out"
SMOKE_N="${SMOKE_N:-500}"
CHUNK_LINES="${CHUNK_LINES:-200000}"
JOBS="${JOBS:-4}"

HOMER_ENV="${HOMER_ENV:-}"
if [[ -n "${HOMER_ENV}" && -d "${HOMER_ENV}" ]]; then
  export PATH="${HOMER_ENV}/bin:${PATH}"
  export LD_LIBRARY_PATH="${HOMER_ENV}/lib:${LD_LIBRARY_PATH:-}"
fi

command -v annotatePeaks.pl >/dev/null || { echo "annotatePeaks.pl not found"; exit 1; }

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
  # HOMER writes a header line starting with PeakID / or with comments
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
    # quick sanity: require Annotation column present
    if ! head -n 1 "${smoke_out}" | grep -q "Annotation"; then
      echo "[03] ERROR smoke output lacks Annotation for ${gkey}" >&2
      exit 1
    fi
    # non-empty gene names or annotations beyond header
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
    # run chunks with limited parallelism
    ls "${chunk_dir}"/part_*.bed | sort | xargs -n1 -P "${JOBS}" -I{} bash -c '
      bed="$1"; fa="$2"; gene="$3"; flag="$4"
      out="${bed%.bed}.homer.txt"
      annotatePeaks.pl "$bed" "$fa" $flag "$gene" > "$out"
    ' _ {} "${fa}" "${gene}" "${flag}"
    # merge: keep header from first, skip headers afterward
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
