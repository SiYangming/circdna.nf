#!/usr/bin/env bash
# 01_make_proteomes.sh -- gffread 提蛋白（cmnode 上执行，幂等）
#
# 注意：gffread 0.12.x 不能直接读 .gz 的 fasta（会 core dump）、也不能正确读 .gz 注释，
# 因此先把基因组与注释解压到 work/ 再用。解压后的 fasta 同时供 SyRI/minimap2 复用。
set -euo pipefail

# 必须激活环境：orthofinder 的 entry point 是 #!/usr/bin/env python3，
# gffread/diamond 等也只在 eccEvolution 里。
source ~/miniforge3/etc/profile.d/conda.sh
conda activate eccEvolution

ROOT="${ECCEVO_ROOT:-/home/siyangming/PlanteccDNADB/eccEvolution}"
REF="${REF_ROOT:-/home/siyangming/PublicDB/reference}"
MAP="${ROOT}/config/species_map.tsv"
JOBS="${JOBS:-4}"

mkdir -p "${ROOT}/work/genomes" "${ROOT}/work/anno" "${ROOT}/work/proteomes"

make_one() {
  local gkey="$1" fa="$2" anno="$3" ext="$4"
  local gfa="${ROOT}/work/genomes/${gkey}.fa"
  local ganno="${ROOT}/work/anno/${gkey}.${ext}"
  local pep="${ROOT}/work/proteomes/${gkey}.pep.fa"

  if [[ ! -s "${gfa}" ]]; then
    zcat -f "${REF}/${fa}" > "${gfa}.tmp" && mv -f "${gfa}.tmp" "${gfa}"
  fi
  if [[ ! -s "${ganno}" ]]; then
    zcat -f "${REF}/${anno}" > "${ganno}.tmp" && mv -f "${ganno}.tmp" "${ganno}"
  fi

  if [[ -s "${pep}" ]]; then
    printf '[01] %-32s cached  %8s proteins\n' "${gkey}" "$(grep -c '^>' "${pep}")"
    return 0
  fi

  gffread -y "${pep}.tmp" -g "${gfa}" "${ganno}" 2> "${pep}.log" || true
  if [[ -s "${pep}.tmp" ]]; then
    # DIAMOND/OrthoFinder 不接受序列里的 '.' '*"（gffread 会把终止密码子写成点），统一去掉
    awk '/^>/{print; next}{gsub(/[.*]/, ""); print}' "${pep}.tmp" > "${pep}.clean"
    mv -f "${pep}.clean" "${pep}"
    rm -f "${pep}.tmp"
  fi
  local n=0
  [[ -s "${pep}" ]] && n=$(grep -c '^>' "${pep}" || true)
  printf '[01] %-32s done    %8s proteins\n' "${gkey}" "${n}"
  if [[ "${n}" -lt 100 ]]; then
    echo "[01][WARN] ${gkey} 蛋白数 ${n} < 100：注释可能无 CDS，该物种将标记 excluded_no_cds" >&2
  fi
}
export -f make_one
export ROOT REF

awk -F'\t' 'NR>1{print $1"\t"$3"\t"$4"\t"$5}' "${MAP}" | \
  xargs -P "${JOBS}" -n 4 bash -c 'make_one "$@"' _

echo "[01] 汇总"
for f in "${ROOT}"/work/proteomes/*.pep.fa; do
  [[ -s "${f}" ]] || continue
  printf '  %-42s %8s\n' "$(basename "${f}" .pep.fa)" "$(grep -c '^>' "${f}")"
done
