#!/usr/bin/env bash
# 02_overlap.sh -- full-scale ATAC overlaps, per-sample openness, and
# deterministic subsamples for permutation / computeMatrix.
set -euo pipefail
source /home/siyangming/miniforge3/etc/profile.d/conda.sh
conda activate eccATAC

ROOT="${ECCATAC_ROOT:-/home/siyangming/PlanteccDNADB/eccATAC}"
cd "${ROOT}"
KEYS=("$@")
if [[ ${#KEYS[@]} -eq 0 ]]; then
  KEYS=(Arabidopsis_thaliana Solanum_lycopersicum Triticum_aestivum Oryza_sativa)
fi
NSUB=20000

for k in "${KEYS[@]}"; do
  loci="in/ecc_beds/${k}.bed"
  bp="work/breakpoints/${k}.bed"
  peaks=$(awk -F'\t' -v k="${k}" '$1==k{print $3}' config/species_map.tsv)
  echo "[02] ${k}: peaks=${peaks}"

  # 1) per-locus peak counts (linear) + capped peak ids for short loci only
  #    (Oryza loci average ~937 kb; -wa -wb would explode on long intervals)
  ID_MAX=10000
  bedtools intersect -c -a "${loci}" -b "${peaks}" | \
    awk -F'\t' 'BEGIN{OFS="\t"} $NF>0{print $4,$NF}' \
    > "work/overlap/${k}_peak_counts.tsv"
  awk -F'\t' -v idmax="${ID_MAX}" 'NR==FNR{n[$1]=$2; next}
       (($3-$2)<=idmax) && ($4 in n){print}' \
    "work/overlap/${k}_peak_counts.tsv" "${loci}" \
    > "work/overlap/${k}_short_open.bed"
  bedtools intersect -wa -wb -a "work/overlap/${k}_short_open.bed" -b "${peaks}" | \
    awk -F'\t' 'BEGIN{OFS="\t"}
      {u=$4; if(c[u]<10){ids[u]=ids[u] (c[u]?";":"") $10; c[u]++}}
      END{for(u in ids) print u,ids[u]}' \
    > "work/overlap/${k}_peak_ids.tsv"
  awk -F'\t' 'BEGIN{OFS="\t"; print "uid","n_peaks","peak_ids"}
      NR==FNR{ids[$1]=$2; next}
      {print $1,$2,(($1 in ids)?ids[$1]:"")}' \
    "work/overlap/${k}_peak_ids.tsv" "work/overlap/${k}_peak_counts.tsv" \
    > "work/overlap/${k}_loci.tsv"
  rm -f "work/overlap/${k}_short_open.bed" "work/overlap/${k}_peak_ids.tsv" \
        "work/overlap/${k}_peak_counts.tsv"
  echo "[02] ${k}: loci with peak hits = $(( $(wc -l < work/overlap/${k}_loci.tsv) - 1 ))"

  # 2) per-sample openness
  rm -f work/overlap/${k}_open_*.txt
  awk -F'\t' -v k="${k}" '$1==k{print $3"\t"$5}' config/atac_samples.tsv | \
  while IFS=$'\t' read -r smp pk; do
    bedtools intersect -u -a "${loci}" -b "${pk}" | cut -f4 | sort -u \
      > "work/overlap/${k}_open_${smp}.txt"
    echo "[02] ${k}: open in ${smp} = $(wc -l < work/overlap/${k}_open_${smp}.txt)"
  done

  python3 - "${k}" <<'PY'
import glob, os, sys
from collections import defaultdict
k = sys.argv[1]
d = defaultdict(list)
files = sorted(glob.glob(f"work/overlap/{k}_open_*.txt"))
for f in files:
    smp = os.path.basename(f)[len(f"{k}_open_"):-4]
    with open(f) as fh:
        for line in fh:
            d[line.strip()].append(smp)
with open(f"work/overlap/{k}_samples_open.tsv", "w") as out:
    out.write("uid\tn_samples_open\tsample_ids\n")
    for uid, smps in d.items():
        out.write(f"{uid}\t{len(smps)}\t{';'.join(smps[:10])}\n")
print(f"[02] {k}: loci open in >=1 sample = {len(d)} ({len(files)} samples)")
PY

  # 3) full-scale breakpoint observation per window spec and class
  : > "work/overlap/${k}_observed.tsv"
  printf "genome_key\twindow_spec\tecc_class\tn_bp\tn_hit\tobs_frac\n" >> "work/overlap/${k}_observed.tsv"
  for spec in 100 250 500 1000; do
    w="work/windows/${k}_${spec}.bed"
    awk -F'\t' -v k="${k}" -v s="${spec}" -v OFS='\t' '
      NR==FNR {tot[$8]++; next}
      {hit[$NF]++}
      END {
        n=0; h=0
        for(c in tot) {
          printf "%s\t%s\t%s\t%d\t%d\t%.6f\n", k, s, c, tot[c], hit[c]+0, (hit[c]+0)/tot[c]
          n += tot[c]; h += hit[c]+0
        }
        printf "%s\t%s\tall\t%d\t%d\t%.6f\n", k, s, n, h, h/n
      }
    ' "${w}" <(bedtools intersect -u -a "${w}" -b "${peaks}" | cut -f8) \
      >> "work/overlap/${k}_observed.tsv"
    echo "[02] ${k}: observed windows ${spec} done"
  done

  # 4) deterministic subsamples (all + per class)
  for cls in all single_source multi_copy multi_source; do
    out="work/subsample/${k}_${cls}.bed"
    if [[ "${cls}" == "all" ]]; then
      bedtools sample -i "${bp}" -n "${NSUB}" -seed 42 > "${out}" 2>/dev/null || cp "${bp}" "${out}"
    else
      n=$(awk -F'\t' -v c="${cls}" '$8==c' "${bp}" | wc -l)
      if [[ "${n}" -eq 0 ]]; then continue; fi
      awk -F'\t' -v c="${cls}" '$8==c' "${bp}" > "${out}.tmp"
      bedtools sample -i "${out}.tmp" -n "${NSUB}" -seed 42 > "${out}" 2>/dev/null || cp "${out}.tmp" "${out}"
      rm -f "${out}.tmp"
    fi
    echo "[02] ${k}: subsample ${cls} = $(wc -l < "${out}")"
  done
done
echo "[02] done"
