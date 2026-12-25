#!/usr/bin/env bash
# 03_run_synteny.sh -- 按 config/synteny_pairs.tsv 跑 DIAMOND blastp + MCScanX
#
# 用法：bash scripts/03_run_synteny.sh [--pairs a__b,c__d] [--with-syri]
#   --pairs      只跑指定配对（抽样验证用）
#   --with-syri  对 synteny_pairs.tsv 里 run_syri=1 的配对额外跑 minimap2 + SyRI（重）
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

source ~/miniforge3/etc/profile.d/conda.sh
conda activate eccEvolution

ROOT="${ECCEVO_ROOT:-/home/siyangming/PlanteccDNADB/eccEvolution}"
MAP="${ROOT}/config/species_map.tsv"
PAIRS="${ROOT}/config/synteny_pairs.tsv"
THREADS="${THREADS:-32}"
ONLY=""
WITH_SYRI=0
while [[ $# -gt 0 ]]; do
  case "$1" in
    --pairs) ONLY="$2"; shift 2 ;;
    --with-syri) WITH_SYRI=1; shift ;;
    *) echo "unknown arg: $1" >&2; exit 1 ;;
  esac
done

cd "${ROOT}"
mkdir -p work/gff work/diamond work/mcscanx work/syri out/synteny

# ---- 1) MCScanX GFF ---------------------------------------------------------
echo "[03] 1/4 生成 MCScanX GFF"
awk -F'\t' 'NR>1{print $1"\t"$4"\t"$5}' "${MAP}" | while IFS=$'\t' read -r gkey anno ext; do
  out="work/gff/${gkey}.gff"
  [[ -s "${out}" ]] && { echo "  cached ${gkey}"; continue; }
  python3 "${SCRIPT_DIR}/06_make_mcscanx_gff.py" --anno "work/anno/${gkey}.${ext}" --out "${out}" \
    --fmt "${ext}" --proteome "work/proteomes/${gkey}.pep.fa"
done

# ---- 2) DIAMOND 数据库 ------------------------------------------------------
echo "[03] 2/4 建 DIAMOND 库"
for pep in work/proteomes/*.pep.fa; do
  gkey=$(basename "${pep}" .pep.fa)
  db="work/diamond/${gkey}"
  [[ -s "${db}.dmnd" ]] && { echo "  cached ${gkey}"; continue; }
  diamond makedb --in "${pep}" -d "${db}" --quiet
  echo "  built ${gkey}"
done

# ---- 3) 逐配对 BLAST + MCScanX ---------------------------------------------
echo "[03] 3/4 逐配对共线性"
while IFS=$'\t' read -r group a b purpose run_syri; do
  [[ "${group}" == "group" ]] && continue
  key="${a}__${b}"
  if [[ -n "${ONLY}" && ",${ONLY}," != *",${key},"* ]]; then continue; fi

  d="work/mcscanx/${key}"
  mkdir -p "${d}"
  if [[ -s "${d}/${key}.collinearity" ]]; then
    echo "  cached ${key}  blocks=$(grep -c '^## Alignment' "${d}/${key}.collinearity")"
  else
    if [[ ! -s "${d}/${key}.blast" ]]; then
      echo "  [${key}] blast..."
      diamond blastp -q "work/proteomes/${a}.pep.fa" -d "work/diamond/${b}" \
        -o "${d}/ab.blast" -f 6 -e 1e-5 --max-target-seqs 10 -p "${THREADS}" --quiet
      diamond blastp -q "work/proteomes/${b}.pep.fa" -d "work/diamond/${a}" \
        -o "${d}/ba.blast" -f 6 -e 1e-5 --max-target-seqs 10 -p "${THREADS}" --quiet
      cat "${d}/ab.blast" "${d}/ba.blast" > "${d}/${key}.blast"
    else
      echo "  [${key}] 复用已有 blast"
    fi
    cat "work/gff/${a}.gff" "work/gff/${b}.gff" > "${d}/${key}.gff"
    ( cd "${d}" && MCScanX "${key}" -a -b 2 -s 5 -e 1e-5 -m 25 > "mcscanx.log" 2>&1 )
    echo "  [${key}] blocks=$(grep -c '^## Alignment' "${d}/${key}.collinearity" 2>/dev/null || echo 0)"
  fi

  # ---- 4) SyRI（可选，重） ----
  if [[ "${WITH_SYRI}" == "1" && "${run_syri}" == "1" ]]; then
    s="work/syri/${key}"
    mkdir -p "${s}"
    if [[ ! -s "${s}/${key}.bam" ]]; then
      echo "  [${key}] minimap2 -ax asm5 ..."
      minimap2 -ax asm5 --eqx -t "${THREADS}" "work/genomes/${a}.fa" "work/genomes/${b}.fa" \
        | samtools sort -@ 8 -o "${s}/${key}.bam" -
      samtools index "${s}/${key}.bam"
      ( cd "${s}" && syri -c "${key}.bam" -r "${ROOT}/work/genomes/${a}.fa" \
          -q "${ROOT}/work/genomes/${b}.fa" -F S --prefix "${key}" > "syri.log" 2>&1 ) \
        || echo "  [${key}] SyRI 失败，见 ${s}/syri.log"
    fi
  fi
done < "${PAIRS}"

# ---- 汇总 ------------------------------------------------------------------
echo "[03] 4/4 汇总"
FIG="${ECCEVO_OUT_DIR:-${ROOT}/out}"
mkdir -p "${FIG}"
{
  printf 'sp_a\tsp_b\tblocks\tgenes_in_blocks\n'
  while IFS=$'\t' read -r group a b purpose run_syri; do
    [[ "${group}" == "group" ]] && continue
    f="work/mcscanx/${a}__${b}/${a}__${b}.collinearity"
    [[ -s "${f}" ]] || continue
    blocks=$(grep -c '^## Alignment' "${f}" || true)
    anchors=$(grep -vc '^#' "${f}" || true)
    printf '%s\t%s\t%s\t%s\n' "${a}" "${b}" "${blocks}" "${anchors}"
  done < "${PAIRS}"
} > "${FIG}/synteny_pairs.tsv"
column -t "${FIG}/synteny_pairs.tsv" 2>/dev/null || cat "${FIG}/synteny_pairs.tsv"
