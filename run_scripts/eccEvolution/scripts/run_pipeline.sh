#!/usr/bin/env bash
# run_pipeline.sh -- eccEvolution 分析全流程（连续编号 00-23，cmnode 上执行）
# 绘图脚本已拆到 03 整合草稿/eccEvolution/scripts/run_plots.sh。
#
# 用法：
#   bash scripts/run_pipeline.sh all                 # 主流程（不含第二期 TE age 11）
#   bash scripts/run_pipeline.sh 00 02 05 07 08
#   bash scripts/run_pipeline.sh sampling
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

ROOT="${ECCEVO_ROOT:-/home/siyangming/PlanteccDNADB/eccEvolution}"
LOGD="${ROOT}/work/logs"
mkdir -p "${LOGD}"
cd "${ROOT}"

run_stage() {
  local s="$1"; shift || true
  local log="${LOGD}/${s}.log"
  echo "==> ${s}  (log: ${log})"
  case "${s}" in
    00) bash "${SCRIPT_DIR}"/00_stage_inputs.sh 2>&1 | tee "${log}" ;;
    01) python3 "${SCRIPT_DIR}"/01_join_ecc_annotation.py --root "${ROOT}" 2>&1 | tee "${log}" ;;
    02) bash "${SCRIPT_DIR}"/02_make_proteomes.sh 2>&1 | tee "${log}" ;;
    03) python3 "${SCRIPT_DIR}"/03_fix_chrom_names.py "$@" 2>&1 | tee "${log}" ;;
    04) bash "${SCRIPT_DIR}"/04_run_orthofinder.sh 2>&1 | tee "${log}" ;;
    05) bash "${SCRIPT_DIR}"/05_run_synteny.sh "$@" 2>&1 | tee "${log}" ;;
    07) python3 "${SCRIPT_DIR}"/07_map_ecc_to_pairs.py --root "${ROOT}" 2>&1 | tee "${log}" ;;
    08) bash "${SCRIPT_DIR}"/08_te_intersect.sh 2>&1 | tee "${log}" ;;
    10) python3 "${SCRIPT_DIR}"/10_te_summary.py --root "${ROOT}" 2>&1 | tee "${log}" ;;
    11) bash "${SCRIPT_DIR}"/11_te_age.sh 2>&1 | tee "${log}" ;;
    12) python3 "${SCRIPT_DIR}"/12_haplotype_subgenome.py --root "${ROOT}" 2>&1 | tee "${log}" ;;
    13) python3 "${SCRIPT_DIR}"/13_merge_summary.py --root "${ROOT}" 2>&1 | tee "${log}" ;;
    14) python3 "${SCRIPT_DIR}"/14_conservation_track.py 2>&1 | tee "${log}" ;;
    15) python3 "${SCRIPT_DIR}"/15_prepare_homer_bg.py "$@" 2>&1 | tee "${log}" ;;
    16) python3 "${SCRIPT_DIR}"/16_diagnose_chr9.py 2>&1 | tee "${log}" ;;
    17) python3 "${SCRIPT_DIR}"/17_chr9_within_anno.py 2>&1 | tee "${log}" ;;
    18) python3 "${SCRIPT_DIR}"/18_te_age_ecc.py "$@" 2>&1 | tee "${log}" ;;
    19) python3 "${SCRIPT_DIR}"/19_annotation_matched.py "$@" 2>&1 | tee "${log}" ;;
    20) python3 "${SCRIPT_DIR}"/20_conservation_upset.py --root "${ROOT}" 2>&1 | tee "${log}" ;;
    21) python3 "${SCRIPT_DIR}"/21_annotate_orthogroups.py "$@" 2>&1 | tee "${log}" ;;
    22) python3 "${SCRIPT_DIR}"/22_length_bin_stats.py "$@" 2>&1 | tee "${log}" ;;
    23) python3 "${SCRIPT_DIR}"/23_prepare_plot_data.py "$@" 2>&1 | tee "${log}" ;;
    *)  echo "[ERROR] unknown stage ${s}" >&2; exit 1 ;;
  esac
}

if [[ "${1:-}" == "all" ]]; then
  for s in 00 02 04 05 07 08 10 12 13; do run_stage "${s}"; done
elif [[ "${1:-}" == "sampling" ]]; then
  echo "[sampling] 抽样验证：Arabidopsis–Oryza 与 Tragopogon hap1–hap2"
  run_stage 00
  run_stage 02
  run_stage 05 --pairs Arabidopsis_thaliana__Oryza_sativa,Tragopogon_porrifolius_hap1__Tragopogon_porrifolius_hap2
  python3 "${SCRIPT_DIR}"/07_map_ecc_to_pairs.py --root "${ROOT}" \
    --pairs-only Arabidopsis_thaliana__Oryza_sativa,Tragopogon_porrifolius_hap1__Tragopogon_porrifolius_hap2
  run_stage 08
else
  for s in "$@"; do run_stage "${s}"; done
fi
echo "[pipeline] done"
