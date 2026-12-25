#!/usr/bin/env bash
# 05_te_intersect.sh -- per-locus TE 归类 + ecc vs 背景的 TE class 富集（文档 4.4 第一期）
#
# 只对 cmnode 上有 RepeatMasker GFF3 的物种执行：
#   Arabidopsis_thaliana, Beta_vulgaris, Daucus_carota, Amaranthus_palmeri_hap1
#   （Amaranthus_palmeri_hap2 有 RM 但无 ecc 位点 → 跳过）
# 其余 genome_key 的 te_class/te_family 记 NA（文档要求：不可用其它版本替代）。
#
# 现有 RM 只有 .gff3（无 divergence 的 .out/.align），所以：
#   te_class ← 第 9 列 Note=（RepeatMasker class，如 Simple_repeat / Unknown）
#   te_family ← 第 9 列 Name=
#   TE 演化年龄为第二期，见 06_te_age.sh
set -euo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

source ~/miniforge3/etc/profile.d/conda.sh
conda activate eccEvolution

ROOT="${ECCEVO_ROOT:-/home/siyangming/PlanteccDNADB/eccEvolution}"
REF="${REF_ROOT:-/home/siyangming/PublicDB/reference}"
MAP="${ROOT}/config/species_map.tsv"
BG_FRAC="${BG_FRAC:-0.1}"
# 数据来源问题：Amaranthus_palmeri_hap1.repeatmasker.gff3.gz 实际是 hap2 坐标
# （序列名从 CM122073 起 = hap2 的 chr1），与 hap1 位点不在同一坐标系，
# 因此 hap1 的 TE 记 NA，不做跨单倍型误配。
SKIP_RM=" Amaranthus_palmeri_hap1 "

cd "${ROOT}"
mkdir -p work/te_intersect out

find_rm() { find "${REF}/$1" -maxdepth 1 -name "*.repeatmasker.gff3.gz" 2>/dev/null | head -1; }

# RM gff3 -> 5 列：chrom start end Name Note
rm_to_bed() {
  zcat "$1" | awk -F'\t' '{
    name="NA"; note="NA"; n=split($9, a, ";");
    for (i=1;i<=n;i++) {
      if (a[i] ~ /^Name=/) name=substr(a[i], 6);
      if (a[i] ~ /^Note=/) note=substr(a[i], 6);
    }
    print $1"\t"$4-1"\t"$5"\t"name"\t"note
  }'
}

# bedtools intersect(-wa -wb) -> 每个位点取重叠最长的 TE：uid start end class family ov
best_per_locus() {
  awk -F'\t' '{
    ov = ($3 < $9 ? $3 : $9) - ($2 > $8 ? $2 : $8);
    k = $4;
    if (!(k in best) || ov > best[k]) { best[k]=ov; cls[k]=$11; fam[k]=$10; ch[k]=$1; st[k]=$2; en[k]=$3 }
  } END {
    for (k in best) print ch[k]"\t"st[k]"\t"en[k]"\t"k"\t"cls[k]"\t"fam[k]"\t"best[k]
  }'
}

while IFS=$'\t' read -r gkey sp fa anno ext hap grp ecc note; do
  [[ "${gkey}" == "genome_key" ]] && continue
  bed="in/ecc_loci/${gkey}.bed"
  [[ -s "${bed}" ]] || { echo "  skip ${gkey}（无 ecc 位点）"; continue; }
  rm_gz=$(find_rm "${sp}")
  [[ -n "${rm_gz}" ]] || { echo "  skip ${gkey}（无 RepeatMasker GFF3）"; continue; }
  if [[ "${SKIP_RM}" == *" ${gkey} "* ]]; then
    echo "  skip ${gkey}（RM 注释坐标系与位点不符，TE 记 NA）"; continue
  fi

  out="work/te_intersect/${gkey}"
  mkdir -p "${out}"
  echo "[05] ${gkey}"

  # bedtools 的 -b 必须是可定位的实体文件，用进程替换会卡住
  rm_bed="${out}/rm.bed"
  [[ -s "${rm_bed}" ]] || rm_to_bed "${rm_gz}" > "${rm_bed}.raw"
  if [[ ! -s "${rm_bed}" ]]; then
    fa_rel=$(awk -F'\t' -v k="${gkey}" '$1==k{print $3}' "${MAP}")
    python3 "${SCRIPT_DIR}/09_rename_rm_bed.py" \
      --bed "${rm_bed}.raw" --sizes "work/chrom_sizes/${gkey}.sizes" \
      --fai "${REF}/${fa_rel}.fai" --out "${rm_bed}"
  fi

  # ecc 区间跨度差异极大（Arabidopsis 均值 54 kb，但 1.1 万个 >1 Mb、最大 29.5 Mb），
  # 直接 intersect 会产生上亿行结果。按跨度分层：
  #   <=1 Mb 用区间本体做 intersect（占 98% 以上）
  #   >1 Mb  只记数量，不参与组成统计（避免少数巨型区间主导结果）
  small="${out}/small.bed"; large="${out}/large.bed"
  awk -v OFS='\t' '$3-$2 <= 1000000' "${bed}" > "${small}"
  awk -v OFS='\t' '$3-$2 >  1000000' "${bed}" > "${large}"
  echo "    区间分层: small=$(wc -l < "${small}")  large(>1Mb)=$(wc -l < "${large}")"

  if [[ ! -s "${out}/hits.tsv.gz" ]]; then
    bedtools intersect -wa -wb -a "${small}" -b "${rm_bed}" 2>/dev/null \
      | best_per_locus | gzip > "${out}/hits.tsv.gz"
  fi
  echo "    命中 TE 的位点: $(zcat "${out}/hits.tsv.gz" | wc -l) / $(wc -l < "${small}")"

  sizes="work/chrom_sizes/${gkey}.sizes"
  if [[ -s "${sizes}" && ! -s "${out}/bg_hits.tsv.gz" ]]; then
    n=$(wc -l < "${small}")
    m=$(awk -v n="${n}" -v f="${BG_FRAC}" 'BEGIN{x=int(n*f); if(x<1)x=1; print x}')
    shuf -n "${m}" "${small}" \
      | bedtools shuffle -i - -g "${sizes}" -chrom -seed 42 2>/dev/null \
      | bedtools intersect -wa -wb -a - -b "${rm_bed}" 2>/dev/null \
      | best_per_locus | gzip > "${out}/bg_hits.tsv.gz"
    echo "    背景位数: $(wc -l < "${small}") -> $(zcat "${out}/bg_hits.tsv.gz" | wc -l) 命中"
  fi
done < "${MAP}"

python3 "${SCRIPT_DIR}/10_te_summary.py" --root "${ROOT}"
