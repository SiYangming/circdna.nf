#!/usr/bin/env bash
# 06_te_age.sh -- 第二期：TE 插入年龄（文档 4.4，方案 A：LTRharvest + LTRdigest，cmnode 本地）
#
# 实测要点（2026-12-13/14）：
#   - gt 无 -seqfile/-seqfs 参数；ltrharvest 只吃 suffixerator 建的索引
#   - ltrdigest 会去找「<genome.fa>.esq」，因此索引名必须与 fasta 完全同名
#   - 省略 -outfileprefix 时 ltrdigest 直接把 GFF3 打到 stdout
#   - GFF3 里 LTR 相似度属性是 ltr_similarity=<百分比>，不是 ldist
#       原始错配率 p = 1 - ltr_similarity/100
#       JC69 进化距离 K = -0.75 * ln(1 - 4/3 * p)
#       age = K / (2μ) / 1e6；默认 μ=1.3e-8（Ma & Bennetzen 2004，植物 LTR-RT 常用）
#       注：ltrharvest 默认 -similar 85（p<=0.15），对应年龄上限约 6.67 Myr，标记 is_censored
#   - Arabidopsis 实测：索引 120 Mb -> 1.06 GB / 约 2 分钟；扫描 5 Mb -> 41 个 LTR / 5.8 s / 37 MB
#
# 大基因组（> MAX_FA_GB）按染色体拆分并行，索引按需生成、跑完即删。
set -euo pipefail

source ~/miniforge3/etc/profile.d/conda.sh
conda activate eccEvolution

ROOT="${ECCEVO_ROOT:-/home/siyangming/PlanteccDNADB/eccEvolution}"
MAP="${ROOT}/config/species_map.tsv"
MU="${MU:-1.3e-8}"        # 每世代每碱基替换率（Ma & Bennetzen 2004，植物 LTR-RT 常用 1.3e-8）
MODE="${MODE:-ltrharvest}"
MAX_FA_GB="${MAX_FA_GB:-2}"
JOBS="${JOBS:-6}"
KEYS="${KEYS:-}"          # 可选：只跑指定 genome_key（逗号分隔），用于抽样验证

cd "${ROOT}"
mkdir -p work/te_age out

run_ltr() {
  local gkey="$1" fa="$2" tag="$3"
  if [[ -s "work/te_age/${tag}.ltrdigest.gff3" && "$(stat -c%s "work/te_age/${tag}.ltrdigest.gff3")" -ge 1000 ]]; then
    echo "[06] ${gkey}${tag#${gkey}} 已有结果，跳过"
    return 0
  fi
  if [[ ! -s "${fa}.esq" ]]; then
    gt suffixerator -db "${fa}" -indexname "${fa}" \
        -tis -suf -lcp -des -ssp -sds -dna > "work/te_age/${tag}.sfx.log" 2>&1
  fi
  gt ltrharvest -index "${fa}" -out "work/te_age/${tag}.ltr.fa" \
      -gff3 "work/te_age/${tag}.ltr.gff3" > "work/te_age/${tag}.ltrharvest.log" 2>&1
  # ltrdigest 要求 GFF3 按坐标排序，ltrharvest 的输出不保证有序（多染色体/大基因组会出现）
  gt gff3 -sort "work/te_age/${tag}.ltr.gff3" > "work/te_age/${tag}.ltr.sorted.gff3" 2> /dev/null
  gt ltrdigest "work/te_age/${tag}.ltr.sorted.gff3" "${fa}" \
      > "work/te_age/${tag}.ltrdigest.gff3" 2> "work/te_age/${tag}.ltrdigest.log" || true
  rm -f "work/te_age/${tag}.ltr.sorted.gff3"
  local n
  n=$(grep -c "^>" "work/te_age/${tag}.ltr.fa" 2>/dev/null || true)
  echo "[06] ${gkey}${tag#${gkey}} LTR=${n:-0}"
}
export -f run_ltr

if [[ "${MODE}" == "ltrharvest" ]]; then
  echo "[06] LTRharvest + LTRdigest（μ=${MU}，并行 ${JOBS}，>${MAX_FA_GB} GB 按染色体拆）"

  # 任务表：gkey  gfa  tag  split(0|1)
  : > work/te_age/tasks.tsv
  while IFS=$'\t' read -r gkey sp fa anno ext hap grp ecc note; do
    [[ "${gkey}" == "genome_key" ]] && continue
    if [[ -n "${KEYS}" && ",${KEYS}," != *",${gkey},"* ]]; then continue; fi
    gfa="work/genomes/${gkey}.fa"
    [[ -s "${gfa}" ]] || { echo "  skip ${gkey}（缺解压基因组）" >&2; continue; }
    gb=$(awk -v s="$(stat -c%s "${gfa}")" 'BEGIN{printf "%.1f", s/1073741824}')
    if awk -v g="${gb}" -v m="${MAX_FA_GB}" 'BEGIN{exit !(g>m)}'; then
      echo "[06] ${gkey} ${gb} GB -> 按染色体拆分"
      while read -r chr len; do
        [[ "${len}" -lt 2000000 ]] && continue
        printf '%s\t%s\t%s\t1\n' "${gkey}" "${gfa}" "${gkey}.${chr}" >> work/te_age/tasks.tsv
      done < "work/chrom_sizes/${gkey}.sizes"
    else
      printf '%s\t%s\t%s\t0\n' "${gkey}" "${gfa}" "${gkey}" >> work/te_age/tasks.tsv
    fi
  done < "${MAP}"

  # 染色体任务：抽序列 -> 建索引 -> ltrharvest/ltrdigest -> 清理该染色体临时文件
  split_run() {
    local gkey="$1" gfa="$2" tag="$3"
    local chr="${tag#${gkey}.}"
    local fa="work/te_age/${tag}.fa"
    [[ -s "${fa}" ]] || samtools faidx "${gfa}" "${chr}" > "${fa}" 2>/dev/null
    run_ltr "${gkey}" "${fa}" "${tag}"
    rm -f "${fa}" "${fa}".* 2>/dev/null || true
  }
  do_task() {
    local gkey="$1" gfa="$2" tag="$3" split="$4"
    if [[ "${split}" == "1" ]]; then split_run "${gkey}" "${gfa}" "${tag}"
    else run_ltr "${gkey}" "${gfa}" "${tag}"; fi
  }
  export -f split_run do_task

  awk -F'\t' '{print $1"\t"$2"\t"$3"\t"$4}' work/te_age/tasks.tsv \
    | xargs -P "${JOBS}" -n 4 bash -c 'do_task "$@"' _

  python3 - "${ROOT}" "${MU}" <<'PY'
import glob, math, os, re, sys
import pandas as pd
root, mu = sys.argv[1], float(sys.argv[2])
rows, summ = [], []
def jc69_age(div, mu):
    p = min(max(div, 0.0), 0.749999)
    k = -0.75 * math.log(1.0 - 4.0 / 3.0 * p)
    return k, k / (2.0 * mu) / 1e6
for f in sorted(glob.glob(os.path.join(root, "work", "te_age", "*.ltrdigest.gff3"))):
    tag = os.path.basename(f).replace(".ltrdigest.gff3", "")
    gk = tag.split(".")[0]
    n = 0
    with open(f) as fh:
        for line in fh:
            if line.startswith("#") or "\t" not in line:
                continue
            m = re.search(r"ltr_similarity=([0-9.]+)", line)
            if not m:
                continue
            sim = float(m.group(1))
            div = max(0.0, 1.0 - sim / 100.0)
            k, age = jc69_age(div, mu)
            censored = div >= 0.15 - 1e-6
            rows.append((gk, tag, sim, div, k, age, censored))
            n += 1
    summ.append((gk, tag, n))
df = pd.DataFrame(rows, columns=["genome_key", "tag", "ltr_similarity",
                                 "divergence", "jc69_distance", "age_myr",
                                 "is_censored"])
df.to_csv(os.path.join(root, "out", "te_age_dist.tsv"), sep="\t", index=False)
pd.DataFrame(summ, columns=["genome_key", "tag", "n_ltr"]).to_csv(
    os.path.join(root, "out", "te_ltr_counts.tsv"), sep="\t", index=False)
print(f"[06] out/te_age_dist.tsv: {len(df)} LTRs, {df.genome_key.nunique()} 物种 (JC69, MU={mu:g})")
print(df.groupby("genome_key")["age_myr"].median().round(2).to_string())
PY
else
  cat <<'EOS'
[06] MODE=repeatmasker：cmnode 未安装 RepeatMasker，且本地无 Dfam/RepBase 库。
  方案一（lab65，已有 repeat_annotation 环境）：RepeatMasker -a -gff -pa 16 -species <sp> <genome.fa>
  方案二（cmnode 现装）：mamba install -n eccEvolution -c bioconda repeatmasker rmblast hmmer trf + Dfam 库
EOS
fi
