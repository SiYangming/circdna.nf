#!/usr/bin/env bash
# ecc_locus_annotation_for_web 流程入口
# 依赖：HOMER (annotatePeaks.pl)、bedtools、python3 (+numpy)、gzip/zcat
# 用法：
#   bash scripts/run_pipeline.sh check                 # 环境检查
#   bash scripts/run_pipeline.sh beds                  # 01->02: 展开引擎表并生成 BED/segment 表
#   bash scripts/run_pipeline.sh prepare [GenomeKey..] # 03: 准备 FASTA/转录本级 GTF/peaks_for_rm
#   bash scripts/run_pipeline.sh homer [GenomeKey..]   # 04: 跑 HOMER（smoke + full + 大表分块）
#   bash scripts/run_pipeline.sh repeats [GenomeKey..] # 05: bedtools 与 RepeatMasker 交集汇总
#   bash scripts/run_pipeline.sh merge [GenomeKey..]   # 06: 回并 HOMER + repeat_hit 主表
#   bash scripts/run_pipeline.sh full [GenomeKey..]    # 全流程 01..10 + 统计
#   RUN_STATS=1 bash scripts/run_pipeline.sh full      # 末尾运行 09 统计汇总
# 环境变量：
#   ECC_INPUT_DIR   引擎表目录（默认 inputs/engine_tables）
#   ECC_ROOT        项目根（默认脚本上级目录）
#   HOMER_ENV       HOMER 安装前缀（可选；会自动加 PATH 与 LD_LIBRARY_PATH）
#   BEDTOOLS        bedtools 可执行文件（默认 bedtools）
#   JOBS            大表/分块并行数（默认 4）
#   RUN_STATS       1=full 末尾运行 09 统计（默认 0）
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "${ROOT}"
export ECC_ROOT="${ECC_ROOT:-${ROOT}}"
export ECC_INPUT_DIR="${ECC_INPUT_DIR:-${ROOT}/inputs/engine_tables}"

if [[ -n "${HOMER_ENV:-}" && -d "${HOMER_ENV}" ]]; then
  export PATH="${HOMER_ENV}/bin:${PATH:-}"
  export LD_LIBRARY_PATH="${HOMER_ENV}/lib:${LD_LIBRARY_PATH:-}"
fi

MODE="${1:-full}"
shift || true

if [[ "${MODE}" == "check" ]]; then
  bash "${ROOT}/scripts/00_check_env.sh"
  exit 0
fi

bash "${ROOT}/scripts/00_check_env.sh"
python3 "${ROOT}/scripts/01_validate_reference.py"

list_keys() {
  ls "${ROOT}/work/beds"/*.bed 2>/dev/null | xargs -n1 basename | sed 's/\.bed$//' | sort
}

order_keys() {
  local -a keys=("$@")
  local -a order=()
  local k
  for k in "${keys[@]}"; do
    [[ "${k}" == "Oryza_sativa" ]] && continue
    order+=("${k}")
  done
  for k in "${keys[@]}"; do
    [[ "${k}" == "Oryza_sativa" ]] && order+=("${k}")
  done
  printf '%s\n' "${order[@]}"
}

case "${MODE}" in
  smoke)
    MAX_ROWS="${MAX_ROWS:-5000}"
    echo "[run] SMOKE max_rows=${MAX_ROWS}"
    rm -f "${ROOT}/out/"*_annotated.tsv.gz
    python3 "${ROOT}/scripts/02_tsv_to_bed.py" --engines CircleSeeker find_circ Flye FLEd --max-rows "${MAX_ROWS}" --input-dir "${ECC_INPUT_DIR}"
    mapfile -t KEYS < <(list_keys)
    FILTERED=()
    for k in "${KEYS[@]}"; do
      case "${k}" in
        Oryza_sativa|Triticum_aestivum) continue ;;
        *) FILTERED+=("${k}") ;;
      esac
    done
    python3 "${ROOT}/scripts/03_prepare_refs.py" --genome-key "${FILTERED[@]}"
    bash "${ROOT}/scripts/04_run_homer.sh" "${FILTERED[@]}"
    bash "${ROOT}/scripts/05_run_repeats.sh" "${FILTERED[@]}"
    python3 "${ROOT}/scripts/06_merge_and_summary.py" --genome-key "${FILTERED[@]}"
    ;;
  beds)
    python3 "${ROOT}/scripts/02_tsv_to_bed.py" --input-dir "${ECC_INPUT_DIR}" "$@"
    ;;
  prepare)
    python3 "${ROOT}/scripts/03_prepare_refs.py" "$@"
    ;;
  homer)
    bash "${ROOT}/scripts/04_run_homer.sh" "$@"
    ;;
  repeats)
    bash "${ROOT}/scripts/05_run_repeats.sh" "$@"
    ;;
  merge)
    python3 "${ROOT}/scripts/06_merge_and_summary.py" "$@"
    ;;
  full|*)
    echo "[run] FULL pipeline"
    rm -f "${ROOT}/out/CIRCexplorer2_annotated.tsv.gz" \
          "${ROOT}/out/CircleFinder_annotated.tsv.gz" \
          "${ROOT}/out/CircleSeeker_annotated.tsv.gz" \
          "${ROOT}/out/FLEd_annotated.tsv.gz" \
          "${ROOT}/out/Flye_annotated.tsv.gz" \
          "${ROOT}/out/find_circ_annotated.tsv.gz"
    python3 "${ROOT}/scripts/02_tsv_to_bed.py" --input-dir "${ECC_INPUT_DIR}"
    mapfile -t KEYS < <(list_keys)
    if [[ $# -gt 0 ]]; then
      ORDER=("$@")
    else
      mapfile -t ORDER < <(order_keys "${KEYS[@]}")
    fi
    python3 "${ROOT}/scripts/03_prepare_refs.py" --genome-key "${ORDER[@]}"
    bash "${ROOT}/scripts/04_run_homer.sh" "${ORDER[@]}"
    bash "${ROOT}/scripts/05_run_repeats.sh" "${ORDER[@]}"
    python3 "${ROOT}/scripts/06_merge_and_summary.py" --genome-key "${ORDER[@]}"
    # RepeatMasker class/family taxonomy（流式 bedtools）
    python3 "${ROOT}/scripts/07_repeat_class_stream.py" --genome-key "${ORDER[@]}" --join-annotated
    # 31 类 GTF feature + 27 类 gene/transcript biotype 注释
    python3 "${ROOT}/scripts/10_gtf_feature_annotate.py" --genome-key "${ORDER[@]}"
    # 合并每物种 summary 为总表
    python3 - "${ROOT}" <<'PY'
import glob, os, sys
root = sys.argv[1]
for prefix, out in (("gtf_feature_summary.d", "out/gtf_feature_summary.tsv"),
                    ("gtf_biotype_summary.d", "out/gtf_biotype_summary.tsv")):
    parts = sorted(glob.glob(os.path.join(root, "out", prefix, "*.tsv")))
    if not parts:
        continue
    with open(os.path.join(root, out), "w") as fo:
        first = True
        for p in parts:
            with open(p) as fi:
                hdr = fi.readline()
                if first:
                    fo.write(hdr)
                    first = False
                for line in fi:
                    fo.write(line)
PY
    # 可选统计
    if [[ "${RUN_STATS:-0}" == "1" ]]; then
      python3 "${ROOT}/scripts/09_aggregate_stats.py" --anno-dir "${ROOT}/out" --out "${ROOT}/out/anno_stats" --jobs "${JOBS:-4}"
    fi
    ;;
esac

echo "[run] done mode=${MODE}"
