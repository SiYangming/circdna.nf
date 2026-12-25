#!/usr/bin/env bash
# run_pipeline.sh —— eccDiff 分析全流程（连续编号 00-23，不绘图）
# 绘图见 scripts/figures/run_plots.sh（本地项目：03 整合草稿/eccDiff/scripts/run_plots.sh）。
# 用法：
#   bash scripts/run_pipeline.sh core    # 主差异分析 00-09（原 run_all 顺序）
#   bash scripts/run_pipeline.sh full    # 00-23 全部分析
#   bash scripts/run_pipeline.sh 06 08 09
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
cd "$SCRIPT_DIR"
if [ -d "$SCRIPT_DIR/../work/data" ] && [ -d "$SCRIPT_DIR/../out/results" ]; then
  DATA="$(cd "$SCRIPT_DIR/../work/data" && pwd)"
  RES="$(cd "$SCRIPT_DIR/../out/results" && pwd)"
else
  ROOT="${ECCDIFF_ROOT:-/home/siyangming/PlanteccDNADB/eccDiff}"
  DATA="$ROOT/work/data"
  RES="$ROOT/out/results"
fi

run_stage() {
  local s="$1"
  case "$s" in
    00) bash "$SCRIPT_DIR"/00_extract_db_samples.sh ;;
    01) Rscript "$SCRIPT_DIR"/01_build_matrices.R ;;
    02) Rscript "$SCRIPT_DIR"/02_presence_fisher.R ;;
    03) bash "$SCRIPT_DIR"/03_fetch_old.sh ;;
    04) Rscript "$SCRIPT_DIR"/04_deseq2_new.R ;;
    05) bash "$SCRIPT_DIR"/05_run_deseq2.sh ;;
    06) Rscript "$SCRIPT_DIR"/06_cm_region_support.R ;;
    07) bash "$SCRIPT_DIR"/07_run_deseq2_cmreg.sh ;;
    08) Rscript "$SCRIPT_DIR"/08_compare.R ;;
    09) Rscript "$SCRIPT_DIR"/09_summary_numbers.R ;;
    10) Rscript "$SCRIPT_DIR"/10_build_gene_sets.R ;;
    11) Rscript "$SCRIPT_DIR"/11_enrich_orgdb.R ;;
    12) Rscript "$SCRIPT_DIR"/12_enrich_gprofiler.R ;;
    13) Rscript "$SCRIPT_DIR"/13_epi_fisher.R ;;
    14) Rscript "$SCRIPT_DIR"/14_rnaseq_assoc.R ;;
    15) Rscript "$SCRIPT_DIR"/15_tf_grn.R ;;
    16) Rscript "$SCRIPT_DIR"/16_cnv_rddm_te.R ;;
    17) Rscript "$SCRIPT_DIR"/17_export_web_query.R ;;
    18) Rscript "$SCRIPT_DIR"/18_cnv_coupling.R ;;
    19) Rscript "$SCRIPT_DIR"/19_te_breakpoint.R ;;
    20) Rscript "$SCRIPT_DIR"/20_rddm_change.R ;;
    21) Rscript "$SCRIPT_DIR"/21_network_multi_evidence.R ;;
    22) Rscript "$SCRIPT_DIR"/22_apply_annotation.R ;;
    23) Rscript "$SCRIPT_DIR"/23_enrich_de_direction.R ;;
    *) echo "[ERROR] unknown stage $s" >&2; exit 1 ;;
  esac
}

case "${1:-core}" in
  core)
    for s in 00 01 02 03 05 06 07 08 09; do echo "== stage $s"; run_stage "$s"; done
    ;;
  full)
    for s in $(seq -w 0 23); do echo "== stage $s"; run_stage "$s"; done
    if [[ "${WITH_SERVER:-0}" == "1" ]]; then
      echo "== server stages (lab65): 在 lab65 上按 scripts/server/s01-s08 顺序执行"
    fi
    ;;
  *)
    for s in "$@"; do echo "== stage $s"; run_stage "$s"; done
    ;;
esac
echo "== done: analysis results -> $RES =="
