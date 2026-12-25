#!/usr/bin/env bash
# 02_run_orthofinder.sh -- OrthoFinder 同源家族 + 物种树（cmnode，需先 conda activate eccEvolution）
#
# 输入：work/proteomes/*.pep.fa（01 产物）
# 输出：work/orthofinder/Results_*/Orthogroups/Orthogroups.tsv
#       work/orthofinder/Results_*/Species_Tree/SpeciesTree_rooted.txt
#
# 说明：
#   - 蛋白数 <100 的物种（注释无 CDS）先在 work/proteomes_excluded/ 里剔除，并在 out 里标记 excluded_no_cds
#   - 单倍型同时输入，OrthoFinder 会把 hap1/hap2 互为旁系；物种树阶段不额外去重（报告里注明）
set -euo pipefail

source ~/miniforge3/etc/profile.d/conda.sh
conda activate eccEvolution

ROOT="${ECCEVO_ROOT:-/home/siyangming/PlanteccDNADB/eccEvolution}"
THREADS="${THREADS:-48}"
ANALYSIS="${ANALYSIS:-16}"
OUTDIR="${ROOT}/work/orthofinder"
MIN_PROT="${MIN_PROT:-100}"

cd "${ROOT}"
# OrthoFinder 3.x 要求 -o 指向的目录不存在；已有结果则直接退出，避免覆盖
mkdir -p "$(dirname "${OUTDIR}")" work/proteomes_excluded
if [[ -d "${OUTDIR}" ]]; then
  if ls -d "${OUTDIR}"/Results_* >/dev/null 2>&1; then
    echo "[02] ${OUTDIR} 已有 Results_*，跳过（如需重跑请先手动移走）"; exit 0
  fi
  rm -rf "${OUTDIR}"
fi

echo "[02] 过滤低蛋白物种（阈值 ${MIN_PROT}）"
for f in work/proteomes/*.pep.fa; do
  [[ -s "${f}" ]] || continue
  n=$(grep -c '^>' "${f}" || true)
  if [[ "${n}" -lt "${MIN_PROT}" ]]; then
    echo "  excluded $(basename "${f}") (${n})"
    mv -f "${f}" work/proteomes_excluded/
  fi
done
ls -1 work/proteomes/*.pep.fa | wc -l | xargs printf '  输入物种数: %s\n'

echo "[02] 运行 OrthoFinder（-t ${THREADS} -a ${ANALYSIS} -S diamond）"
orthofinder -f work/proteomes -t "${THREADS}" -a "${ANALYSIS}" -S diamond -o "${OUTDIR}" 2>&1 | tail -30

RES=$(ls -d "${OUTDIR}"/Results_* 2>/dev/null | sort | tail -1)
[[ -n "${RES}" ]] || { echo "[ERROR] 未找到 Results_ 目录" >&2; exit 1; }
echo "[02] 结果目录: ${RES}"
ln -sfn "$(basename "${RES}")" "${OUTDIR}/latest"

echo "[02] Orthogroups 行数: $(wc -l < "${RES}/Orthogroups/Orthogroups.tsv")"
echo "[02] 物种树: ${RES}/Species_Tree/SpeciesTree_rooted.txt"
cat "${RES}/Species_Tree/SpeciesTree_rooted.txt" 2>/dev/null || true
