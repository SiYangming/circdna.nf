#!/usr/bin/env bash
# eccAnnotation merged-table annotation pipeline
# Usage:
#   bash scripts/run_pipeline.sh full
#   bash scripts/run_pipeline.sh check
#   bash scripts/run_pipeline.sh prepare|targets
#   bash scripts/run_pipeline.sh refs [GenomeKey...]
#   bash scripts/run_pipeline.sh homer|repeats|gtf|assembly [GenomeKey...]
set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DATA_ROOT="${ECC_DATA_ROOT:-/home/siyangming/PlanteccDNADB/eccAnnotation}"
if [[ ! -d "${DATA_ROOT}" ]]; then DATA_ROOT="$(cd "${HERE}/.." && pwd)"; fi
export ECC_DATA_ROOT="${DATA_ROOT}"
export ECC_CONFIG="${ECC_CONFIG:-${DATA_ROOT}/config}"
export ECC_WORK_DIR="${ECC_WORK_DIR:-${DATA_ROOT}/work}"
export ECC_OUT_DIR="${ECC_OUT_DIR:-${DATA_ROOT}/out}"
export ECC_INPUT_DIR="${ECC_INPUT_DIR:-${DATA_ROOT}/in/dedup_cross_sample}"
export ECC_OLD_OUT="${ECC_OLD_OUT:-${HOME}/_archive/eccAnnotation_old_20261224/out}"
export ECC_ENV_DIR="${ECC_ENV_DIR:-${HOME}/miniforge3/envs/eccAnnotation}"
export PATH="${ECC_ENV_DIR}/bin:${PATH}"
export LD_LIBRARY_PATH="${ECC_ENV_DIR}/lib:${LD_LIBRARY_PATH:-}"
export BEDTOOLS="${BEDTOOLS:-${ECC_ENV_DIR}/bin/bedtools}"
export HOMER_BIN="${HOMER_BIN:-${ECC_ENV_DIR}/bin/annotatePeaks.pl}"
PY="${ECC_PY:-${ECC_ENV_DIR}/bin/python3}"
[[ -x "${PY}" ]] || PY="$(command -v python3)"
JOBS="${JOBS:-4}"
SORT_THREADS="${SORT_THREADS:-4}"

MODE="${1:-full}"
shift || true

list_keys() {
  ls "${ECC_WORK_DIR}/beds"/*.bed 2>/dev/null | xargs -n1 basename | sed 's/\.bed$//' | sort
}

ordered_keys() {
  local -a keys=("$@")
  local -a out=()
  local k
  for k in "${keys[@]}"; do
    case "${k}" in Oryza_sativa|Triticum_aestivum) continue ;; esac
    out+=("${k}")
  done
  for k in "${keys[@]}"; do
    case "${k}" in Oryza_sativa|Triticum_aestivum) out+=("${k}") ;; esac
  done
  printf '%s\n' "${out[@]}"
}

case "${MODE}" in
  check)
    bash "${HERE}/00_check_env.sh"
    bash "${HERE}/00_stage_external.sh"
    "${PY}" "${HERE}/01_validate_reference.py"
    ;;
  prepare|targets)
    "${PY}" "${HERE}/11_extract_old_annotations.py" --old-out "${ECC_OLD_OUT}" --sort-threads "${SORT_THREADS}"
    "${PY}" "${HERE}/02_merged_to_bed.py" --sort-threads "${SORT_THREADS}"
    ;;
  refs)
    "${PY}" "${HERE}/03_prepare_refs.py" --genome-key "$@"
    ;;
  homer)
    bash "${HERE}/04_run_homer.sh" "$@"
    ;;
  repeats)
    bash "${HERE}/05_run_repeats.sh" "$@"
    ;;
  repeat-class)
    for gkey in "$@"; do
      if [[ "${gkey}" == "Oryza_sativa" ]]; then
        rm_gff="$(awk -F'\t' -v k="${gkey}" 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} $h["genome_key"]==k{print $h["repeat_gff"]; exit}' "${ECC_CONFIG}/reference_map.tsv")"
        "${PY}" "${HERE}/08_repeat_parallel.py" --genome-key "${gkey}" \
          --bed "${ECC_WORK_DIR}/refs/${gkey}/peaks_for_rm.bed" --rm "${rm_gff}" \
          --work "${ECC_WORK_DIR}/repeats_para" \
          --uid-out "${ECC_WORK_DIR}/repeats/${gkey}.uid_classes.tsv.gz" \
          --taxonomy "${ECC_OUT_DIR}/repeat_class_taxonomy_summary.tsv" --jobs "${JOBS}"
      else
        "${PY}" "${HERE}/07_repeat_class_stream.py" --genome-key "${gkey}"
      fi
    done
    ;;
  gtf)
    if [[ $# -gt 0 ]]; then
      "${PY}" "${HERE}/10_gtf_feature_annotate.py" --genome-key "$@"
    else
      mapfile -t GTF_KEYS < <(list_keys)
      "${PY}" "${HERE}/10_gtf_feature_annotate.py" --genome-key "${GTF_KEYS[@]}"
    fi
    ;;
  assembly)
    "${PY}" "${HERE}/06_build_new_annotations.py" --genome-key "$@"
    "${PY}" "${HERE}/12_assemble_merged_annotated.py"
    ;;
  rebuild-multiseg)
    raw_dir="${ECC_OLD_RAW_DIR:-${HOME}/_archive/eccAnnotation_old_20261224/raw_engine_inputs}"
    "${PY}" "${HERE}/build_multiseg_segments.py" --database-dir "${raw_dir}" \
      --out "${ECC_INPUT_DIR}/eccDNA_all_engines_multiseg_segments.tsv.gz"
    ;;
  full)
    bash "${HERE}/00_check_env.sh"
    bash "${HERE}/00_stage_external.sh"
    "${PY}" "${HERE}/01_validate_reference.py"
    "${PY}" "${HERE}/11_extract_old_annotations.py" --old-out "${ECC_OLD_OUT}" --sort-threads "${SORT_THREADS}"
    "${PY}" "${HERE}/02_merged_to_bed.py" --sort-threads "${SORT_THREADS}"
    mapfile -t KEYS < <(list_keys)
    if [[ ${#KEYS[@]} -eq 0 ]]; then
      echo "[run] no missing BEDs; nothing to supplement"
    else
      if [[ $# -gt 0 ]]; then ORDER=("$@"); else mapfile -t ORDER < <(ordered_keys "${KEYS[@]}"); fi
      "${PY}" "${HERE}/03_prepare_refs.py" --genome-key "${ORDER[@]}"
      bash "${HERE}/04_run_homer.sh" "${ORDER[@]}"
      bash "${HERE}/05_run_repeats.sh" "${ORDER[@]}"
      for gkey in "${ORDER[@]}"; do
        if [[ "${gkey}" == "Oryza_sativa" ]]; then
          rm_gff="$(awk -F'\t' -v k="${gkey}" 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} $h["genome_key"]==k{print $h["repeat_gff"]; exit}' "${ECC_CONFIG}/reference_map.tsv")"
          "${PY}" "${HERE}/08_repeat_parallel.py" --genome-key "${gkey}" \
            --bed "${ECC_WORK_DIR}/refs/${gkey}/peaks_for_rm.bed" --rm "${rm_gff}" \
            --work "${ECC_WORK_DIR}/repeats_para" \
            --uid-out "${ECC_WORK_DIR}/repeats/${gkey}.uid_classes.tsv.gz" \
            --taxonomy "${ECC_OUT_DIR}/repeat_class_taxonomy_summary.tsv" --jobs "${JOBS}"
        else
          "${PY}" "${HERE}/07_repeat_class_stream.py" --genome-key "${gkey}"
        fi
      done
      "${PY}" "${HERE}/10_gtf_feature_annotate.py" --genome-key "${ORDER[@]}"
      "${PY}" "${HERE}/06_build_new_annotations.py" --genome-key "${ORDER[@]}"
    fi
    "${PY}" "${HERE}/12_assemble_merged_annotated.py"
    ;;
  *)
    echo "unknown mode: ${MODE}" >&2
    exit 1
    ;;
esac

echo "[run] done mode=${MODE}"
