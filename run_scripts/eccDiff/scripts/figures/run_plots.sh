#!/usr/bin/env bash
# run_plots.sh —— eccDiff 绘图（cmnode：读 out/results、work/data，写 out/figures；本地：02 萃取/eccDiff + 03 整合草稿）
set -euo pipefail
HERE="$(cd "$(dirname "$0")" && pwd)"
cd "$HERE"

for s in FigureD_01_loci_per_sample FigureD_02_length_distribution FigureD_03_support_ecdf \
         FigureD_04_replicate_jaccard FigureD_05_region_overlap FigureD_06_cm_to_db_support \
         FigureD_07_support_scatter FigureD_08_status_composition FigureD_09_de_counts \
         FigureD_10_log2fc_scatter FigureD_11_volcano_old_CM_leaf FigureD_12_volcano_new_CE2_leaf FigureD_13_volcano_new_CF_leaf \
         FigureD_14_volcano_new_DB_leaf FigureD_15_volcano_new_find_circ_leaf \
         FigureD_16_expression_heatmap FigureD_17_volcano_root FigureD_18_volcano_support_heatmap \
         FigureD_19_upset FigureE_01_enrich_new FigureE_02_enrich_old FigureE_03_epi_new \
         FigureE_04_epi_old FigureE_05_engine_supp FigureL_01_rnaseq FigureL_02_tf_grn FigureL_03_cnv_rddm_te \
         FigureL_04_supp FigureL_05_cnv_coupling FigureL_06_te_breakpoint \
         FigureL_07_atac_profile FigureL_08_rddm_change FigureL_09_multi_evidence \
         FigureS_01_circos FigureS_02_tracks FigureS_03_sankey \
         FigureS_04_breakpoint_multitrack; do
  [[ -f "${s}.R" ]] || { echo "[skip] ${s}.R 不在本地（需从 lab65 同步）" >&2; continue; }
  echo "== ${s}.R"
  Rscript "${s}.R"
done
echo "[plots] eccDiff complete"
