#!/usr/bin/env bash
# s02_epi_overlap.sh —— 新位点 × ATAC/WGBS/siRNA 特征（lab65）
# 输出：epi_atac.tsv / epi_dmr.tsv / epi_sirna.tsv 到 $OUT
set -euo pipefail
S=${S:-/home/siyangming/PlanteccDNADB/eccDiff}
OUT=${OUT:-$S/work/_eccDiff_stage/enrich}
BEDS=$S/out/results/epigenome/beds
BT=${BT:-/home/siyangming/miniforge3/envs/eccEvolution/bin/bedtools}
[ -x "$BT" ] || BT=bedtools
LOCI=$OUT/loci.bed
[ -s "$LOCI" ] || { echo "missing $LOCI"; exit 1; }
# 旧特征 bed 使用 chr1..chr12；这里加前缀仅用于 intersect，输出仍保留原 locus_id
awk -F'\t' -v OFS='\t' '{print "chr"$1,$2,$3,$4}' "$LOCI" > "$OUT/loci_chr.bed"
LOCI=$OUT/loci_chr.bed

# ---------- ATAC / OCR / repro（统一成 4 列: chrom,start,end,signal） ----------
: > "$OUT/epi_atac.tsv"
for f in "$BEDS"/atac_ATAC_*.bed "$BEDS"/atac_repro_*.bed "$BEDS"/ocr_*.bed; do
  [ -s "$f" ] || continue
  feat=$(basename "$f" .bed)
  tmp=$OUT/_t.bed
  awk -F'\t' -v OFS='\t' 'NF>=4{print $1,$2,$3,$4; next} {print $1,$2,$3,1}' "$f" > "$tmp"
  "$BT" intersect -a "$LOCI" -b "$tmp" -wao -nonamecheck 2>/dev/null \
    | awk -F'\t' -v OFS='\t' -v feat="$feat" '
        $9>0 {k=$4; n[k]++; bp[k]+=$9; if($8+0>mx[k]) mx[k]=$8+0}
        END{for(k in n) print feat,k,n[k],bp[k],mx[k]}' >> "$OUT/epi_atac.tsv"
  rm -f "$tmp"
done
echo "[s02] atac rows: $(wc -l < "$OUT/epi_atac.tsv")"

# ---------- DMR（6 列: chrom,start,end,qval,diff,sig） ----------
: > "$OUT/epi_dmr.tsv"
for f in "$BEDS"/dmr_*.bed; do
  [ -s "$f" ] || continue
  feat=$(basename "$f" .bed)
  "$BT" intersect -a "$LOCI" -b "$f" -wao -nonamecheck 2>/dev/null \
    | awk -F'\t' -v OFS='\t' -v feat="$feat" '
        $11>0 {k=$4; n[k]++; sg[k]+=$10; df[k]+=$9; if($8+0<mnq[k]||!(k in mnq)) mnq[k]=$8+0}
        END{for(k in n) print feat,k,n[k],sg[k],df[k],mnq[k]}' >> "$OUT/epi_dmr.tsv"
done
echo "[s02] dmr rows: $(wc -l < "$OUT/epi_dmr.tsv")"

# ---------- 24nt siRNA（13 列: chrom,start,end,name,mirna,+8 组 counts） ----------
SIR=$BEDS/sirna_24nt_clusters.bed
if [ -s "$SIR" ]; then
  "$BT" intersect -a "$LOCI" -b "$SIR" -wao -nonamecheck 2>/dev/null \
    | awk -F'\t' -v OFS='\t' '
        $18>0 {k=$4; n[k]++; if($9=="Y") mi[k]++;
               for(i=0;i<8;i++) s[k,i]+=$(10+i)}
        END{for(k in n){
          printf "%s\t%s\t%s\t%d", "sirna_24nt", k, n[k], mi[k]+0;
          for(i=0;i<8;i++) printf "\t%.0f", s[k,i]+0;
          printf "\n"}}' > "$OUT/epi_sirna.tsv"
fi
echo "[s02] sirna rows: $(wc -l < "$OUT/epi_sirna.tsv")"
echo "[s02] DONE"
