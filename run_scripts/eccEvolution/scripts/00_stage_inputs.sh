#!/usr/bin/env bash
# 00_stage_inputs.sh -- 输入归位（cmnode 上执行，幂等）
#   1) 校验参考 fasta/注释
#   2) in/refs/ 建 15 个物种目录符号链接（不复制 21 GB）
#   3) 从 eccAnnotation 旧归档（~/_archive/eccAnnotation_old_20261224）复制 work/beds/*.bed
#   4) 从旧归档复制「稳定」物种的 annotated tsv（被后台批次重写的物种先跳过）
#   5) 生成 in/ecc_loci/{genome_key}.tsv（bed 坐标 + 注释列，缺失填 NA）
#   6) 生成 work/chrom_sizes/{species}.sizes
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

ROOT="${ECCEVO_ROOT:-/home/siyangming/PlanteccDNADB/eccEvolution}"
REF="${REF_ROOT:-/home/siyangming/PublicDB/reference}"
ANNO_OLD="${ECCANNO_OLD:-${HOME}/_archive/eccAnnotation_old_20261224}"
MAP="${ROOT}/config/species_map.tsv"

# eccAnnotation 后台批次已于 2026-12-13 05:05 全部收尾（实测无进程、mtime 稳定），
# 16 个物种的 annotated tsv 均可直接使用；保留该变量便于将来再遇到重写时临时挂起。
PENDING_ANNO=" "

mkdir -p "${ROOT}"/{in/ecc_loci,in/refs,in/ecc_anno,work/chrom_sizes}

echo "[00] 1/6 校验参考文件"
awk -F'\t' 'NR>1{print $1"\t"$3"\t"$4}' "${MAP}" | while IFS=$'\t' read -r key fa anno; do
  [[ -s "${REF}/${fa}"   ]] || { echo "[ERROR] missing fasta ${REF}/${fa}" >&2; exit 1; }
  [[ -s "${REF}/${anno}" ]] || { echo "[ERROR] missing anno  ${REF}/${anno}" >&2; exit 1; }
  printf '  ok  %s\n' "${key}"
done

echo "[00] 2/6 建参考符号链接"
awk -F'\t' 'NR>1{print $2}' "${MAP}" | sort -u | while read -r sp; do
  ln -sfn "${REF}/${sp}" "${ROOT}/in/refs/${sp}"
done
ls -1 "${ROOT}/in/refs" | wc -l | xargs printf '  refs 链接数: %s\n'

echo "[00] 3/6 复制唯一区间 BED（eccAnnotation 旧归档）"
rsync -a --info=stats1 "${ANNO_OLD}/work/beds/" "${ROOT}/in/ecc_loci/" \
  --include='*.bed' --exclude='*' 2>&1 | tail -3

echo "[00] 4/6 复制 annotated tsv（仅稳定物种）"
for key in $(awk -F'\t' 'NR>1 && $8!="NA"{print $1"|"$8}' "${MAP}"); do
  gkey="${key%%|*}"; f="${key##*|}"
  if [[ "${PENDING_ANNO}" == *" ${gkey} "* ]]; then
    echo "  skip ${gkey}（旧批次重写中，注释列暂 NA）"
    continue
  fi
  rsync -a --info=stats1 "${ANNO_OLD}/out/${f}" "${ROOT}/in/ecc_anno/${f}" 2>&1 | tail -1
done

echo "[00] 5/6 生成 in/ecc_loci/{genome_key}.tsv"
python3 "${SCRIPT_DIR}/01_join_ecc_annotation.py" \
  --root "${ROOT}" --map "${MAP}"

echo "[00] 6/6 生成 chrom sizes（按 genome_key，单倍型各自一份）"
gen_sizes() {
  local gkey="$1" fa="$2"
  local out="${ROOT}/work/chrom_sizes/${gkey}.sizes"
  [[ -s "${out}" ]] && { echo "  exist ${gkey}"; return 0; }
  zcat -f "${REF}/${fa}" | awk '/^>/{if(n){print n"\t"l}; n=substr($1,2); l=0; next}{l+=length($0)}END{if(n)print n"\t"l}' \
    > "${out}.tmp" && mv "${out}.tmp" "${out}"
  echo "  done  ${gkey}  $(wc -l < "${out}") seqs"
}
export -f gen_sizes
export ROOT REF
awk -F'\t' 'NR>1{print $1"\t"$3}' "${MAP}" | xargs -P 6 -n 2 bash -c 'gen_sizes "$@"' _

echo "[00] 完成"
