#!/usr/bin/env bash
# "${BEDTOOLS}" intersect peaks vs RepeatMasker GFF3
set -euo pipefail

ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "${ROOT}"
REF_MAP="${ROOT}/config/reference_map.tsv"
WORK="${ROOT}/work"
OUT="${ROOT}/out"

BEDTOOLS="${BEDTOOLS:-bedtools}"
command -v "${BEDTOOLS}" >/dev/null || { echo "bedtools not found (set BEDTOOLS=/path/to/bedtools)"; exit 1; }

mkdir -p "${WORK}/repeats" "${OUT}"

lookup() {
  local gkey="$1" col="$2"
  awk -F'\t' -v k="$gkey" -v c="$col" 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} $h["genome_key"]==k{print $h[c]; exit}' "${REF_MAP}"
}

KEYS=("$@")
if [[ ${#KEYS[@]} -eq 0 ]]; then
  mapfile -t KEYS < <(ls "${WORK}/beds"/*.bed 2>/dev/null | xargs -n1 basename | sed 's/\.bed$//' | sort)
fi

: > "${OUT}/repeat_class_summary.tsv"
echo -e "genome_key\trepeat_class\tn_overlaps" > "${OUT}/repeat_class_summary.tsv"

for gkey in "${KEYS[@]}"; do
  run="$(lookup "${gkey}" run_repeat)"
  if [[ "${run}" != "1" ]]; then
    echo "[04] skip repeat ${gkey}"
    continue
  fi
  rm_gff="$(lookup "${gkey}" repeat_gff)"
  bed="${WORK}/refs/${gkey}/peaks_for_rm.bed"
  if [[ -z "${rm_gff}" || "${rm_gff}" == "NA" ]]; then
    echo "[04] no RM for ${gkey}"
    continue
  fi
  if [[ ! -s "${bed}" ]]; then
    echo "[04] missing ${bed}" >&2
    exit 1
  fi

  hit_u="${WORK}/repeats/${gkey}.hit.bed"
  hit_wb="${WORK}/repeats/${gkey}.wb.tsv"
  uid_hit="${WORK}/repeats/${gkey}.uid_hit.txt"

  echo "[04] intersect ${gkey}"
  # -u: unique peak hits
  if [[ "${rm_gff}" == *.gz ]]; then
    "${BEDTOOLS}" intersect -u -a "${bed}" -b <(zcat "${rm_gff}") > "${hit_u}"
    "${BEDTOOLS}" intersect -wa -wb -a "${bed}" -b <(zcat "${rm_gff}") > "${hit_wb}" || true
  else
    "${BEDTOOLS}" intersect -u -a "${bed}" -b "${rm_gff}" > "${hit_u}"
    "${BEDTOOLS}" intersect -wa -wb -a "${bed}" -b "${rm_gff}" > "${hit_wb}" || true
  fi

  # uid is 4th column in BED
  awk -F'\t' '{print $4}' "${hit_u}" | sort -u > "${uid_hit}"

  # summarize Motif/class from GFF attrs (column 9 of GFF side; after BED cols)
  # BED may be 4 or 6 cols; detect
  python3 - "${gkey}" "${hit_wb}" "${OUT}/repeat_class_summary.tsv" <<'PY'
import sys, re
from collections import Counter
gkey, wb, out = sys.argv[1], sys.argv[2], sys.argv[3]
ctr = Counter()
try:
    fh = open(wb)
except FileNotFoundError:
    sys.exit(0)
with fh:
    for line in fh:
        parts = line.rstrip("\n").split("\t")
        if len(parts) < 9:
            continue
        # find GFF-like block: has 9 cols ending with attributes containing Motif= or class
        # BED4 + GFF9 = 13; BED6 + GFF9 = 15
        if len(parts) >= 13:
            attrs = parts[-1]
            # Motif=NAME#class/family or similar RepeatMasker
            m = re.search(r"Motif=([^;\s]+)", attrs)
            klass = "unknown"
            if m:
                name = m.group(1)
                if "#" in name:
                    klass = name.split("#", 1)[1]
                else:
                    klass = name
            else:
                m2 = re.search(r"(?:class|family|rpt_family|Name)=([^;\s]+)", attrs, re.I)
                if m2:
                    klass = m2.group(1)
            ctr[klass] += 1
with open(out, "a") as o:
    for k, n in sorted(ctr.items(), key=lambda x: -x[1]):
        o.write(f"{gkey}\t{k}\t{n}\n")
PY

  echo "[04] ${gkey} hits=$(wc -l < "${hit_u}")"
done
