#!/usr/bin/env bash
# run_pipeline.sh -- eccATAC analysis-only pipeline (cmnode / lab65).
# 绘图已拆到 03 整合草稿/eccATAC/scripts/run_plots.sh。
# 阶段编号为连续编号：00-18。
set -euo pipefail
source /home/siyangming/miniforge3/etc/profile.d/conda.sh
conda activate eccATAC

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="${ECCATAC_ROOT:-/home/siyangming/PlanteccDNADB/eccATAC}"
cd "${ROOT}"
mkdir -p work/logs

ORDER=(Arabidopsis_thaliana Solanum_lycopersicum Triticum_aestivum Oryza_sativa)
FROM="${FROM:-03}"
PROCS="${PROCS:-16}"

stage_ge () { [[ "$1" -ge "${FROM}" ]]; }

if stage_ge 03; then
  bash "${SCRIPT_DIR}"/03_init_cmnode.sh 2>&1 | tee work/logs/03_init.log
fi
if stage_ge 04; then
  bash "${SCRIPT_DIR}"/04_make_windows.sh 2>&1 | tee work/logs/04_windows.log
fi
if stage_ge 05; then
  bash "${SCRIPT_DIR}"/05_overlap.sh 2>&1 | tee work/logs/05_overlap.log
fi
if stage_ge 06; then
  pids=()
  for k in "${ORDER[@]}"; do
    Rscript "${SCRIPT_DIR}"/06_permutation.R "${k}" > "work/logs/06_perm_${k}.log" 2>&1 &
    pids+=($!)
  done
  for p in "${pids[@]}"; do wait "$p"; done
  echo "[run] 06 permutation done"
fi
if stage_ge 07; then
  bash "${SCRIPT_DIR}"/07_deeptools.sh 2>&1 | tee work/logs/07_deeptools.log
fi
if stage_ge 08; then
  for k in "${ORDER[@]}"; do
    python3 "${SCRIPT_DIR}"/08_signal.py --species "${k}" --mode both --procs "${PROCS}" \
      2>&1 | tee -a "work/logs/08_signal_${k}.log"
  done
fi
if stage_ge 09; then
  bash "${SCRIPT_DIR}"/09_motif.sh 2>&1 | tee work/logs/09_motif.log
fi
if stage_ge 10; then
  for k in "${ORDER[@]}"; do
    python3 "${SCRIPT_DIR}"/10_merge_summary.py --species "${k}" 2>&1 | tee -a "work/logs/10_merge_${k}.log"
  done
fi
if stage_ge 11; then
  python3 "${SCRIPT_DIR}"/11_drought_atac.py 2>&1 | tee work/logs/11_drought_atac.log
fi
if stage_ge 12; then
  python3 "${SCRIPT_DIR}"/12_annotate_merge.py 2>&1 | tee work/logs/12_annotate_merge.log
fi
if stage_ge 13; then
  python3 "${SCRIPT_DIR}"/13_annotation_tables.py 2>&1 | tee work/logs/13_annotation_tables.log
fi
if stage_ge 14; then
  python3 "${SCRIPT_DIR}"/14_drought_annotation.py 2>&1 | tee work/logs/14_drought_annotation.log
fi
if stage_ge 15; then
  python3 "${SCRIPT_DIR}"/15_te_atac.py 2>&1 | tee work/logs/15_te_atac.log
fi
if stage_ge 16; then
  bash "${SCRIPT_DIR}"/16_make_matrix_1k.sh 2>&1 | tee work/logs/16_matrix_1k.log
fi
if stage_ge 17; then
  for k in "${ORDER[@]}"; do
    python3 "${SCRIPT_DIR}"/17_make_class_points.py --species "${k}" \
      2>&1 | tee -a "work/logs/17_make_class_points.log"
  done
fi
if stage_ge 18; then
  bash "${SCRIPT_DIR}"/18_class_profiles.sh 2>&1 | tee work/logs/18_class_profiles.log
fi

echo "[run] eccATAC analysis complete"
