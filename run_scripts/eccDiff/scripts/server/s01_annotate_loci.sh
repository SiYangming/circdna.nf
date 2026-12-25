#!/usr/bin/env bash
# s01_annotate_loci.sh —— 在 lab65 上给新 eccDatabase 位点做基因/元件/重复注释
# 输入 : $OUT/region_table.tsv（本地 data/new/DB/region_table.tsv 上传）
# 输出 : $OUT/locus_genes.tsv
set -euo pipefail

S=${S:-/home/siyangming/PlanteccDNADB/eccDiff}
OUT=${OUT:-$S/work/_eccDiff_stage/enrich}
BED=$S/out/results/annotation/annot_beds
BT=${BT:-/home/siyangming/miniforge3/envs/eccEvolution/bin/bedtools}
mkdir -p "$OUT"

[ -s "$OUT/region_table.tsv" ] || { echo "missing $OUT/region_table.tsv"; exit 1; }
[ -x "$BT" ] || BT=bedtools

# 1) 位点 BED：locus_id, chrom, start, end（核 + ≤1 Mb）
awk -F'\t' 'NR>1 && $11=="nuclear" && $5<=1000000 {
  print $2"\t"$3"\t"$4"\t"$1
}' "$OUT/region_table.tsv" | sort -k1,1 -k2,2n > "$OUT/loci.bed"
echo "[s01] loci: $(wc -l < "$OUT/loci.bed")"

ov_bp () {  # $1=feature bed, $2=out prefix
  "$BT" intersect -a "$OUT/loci.bed" -b "$1" -wao -nonamecheck 2>/dev/null \
    | awk -F'\t' -v OFS='\t' '{k=$4; bp[k]+=$8} END{for(k in bp) print k,bp[k]}' \
    | sort -k1,1 > "$2"
}
ov_bp "$BED/promoter.bed"   "$OUT/_promoter.tsv"
ov_bp "$BED/exon.bed"       "$OUT/_exon.tsv"
ov_bp "$BED/cds.bed"        "$OUT/_cds.tsv"
ov_bp "$BED/intron.bed"     "$OUT/_intron.tsv"
ov_bp "$BED/utr.bed"        "$OUT/_utr.tsv"

# 基因 ID（gene_attr.bed 第 4 列为基因 ID）
"$BT" intersect -a "$OUT/loci.bed" -b "$BED/gene_attr.bed" -wao -nonamecheck 2>/dev/null \
  | awk -F'\t' -v OFS='\t' '{k=$4; if($8!="." && $8!="") g[k]=g[k]";"$8} END{for(k in g){sub(/^;/,"",g[k]); print k,g[k]}}' \
  | sort -k1,1 > "$OUT/_genes.tsv"

# 重复：总 bp + class 列表（repeats_rm.bed 第 5 列为 class）
if [ -s "$BED/repeats_rm.bed" ]; then
  "$BT" intersect -a "$OUT/loci.bed" -b "$BED/repeats_rm.bed" -wao -nonamecheck 2>/dev/null \
    | awk -F'\t' -v OFS='\t' '{k=$4; bp[k]+=$10; if($10>0) cls[k]=cls[k]";"$9}
        END{for(k in bp){
          m=split(cls[k],a,";"); delete u; s="";
          for(i=1;i<=m;i++) if(a[i]!="" && !(a[i] in u)){u[a[i]]=1; s=s (s==""?"":";") a[i]}
          print k,bp[k],s
        }}' \
    | sort -k1,1 > "$OUT/_repeat.tsv"
else
  : > "$OUT/_repeat.tsv"
fi

# 2) 合并（全部在 BEGIN 内读完再退出，避免 awk 把中间文件当主输入）
awk -F'\t' -v OFS='\t' '
  BEGIN{
    while((getline l < ARGV[1])>0){split(l,a,"\t"); g[a[1]]=a[2]}
    while((getline l < ARGV[2])>0){split(l,a,"\t"); pr[a[1]]=a[2]}
    while((getline l < ARGV[3])>0){split(l,a,"\t"); ex[a[1]]=a[2]}
    while((getline l < ARGV[4])>0){split(l,a,"\t"); cd[a[1]]=a[2]}
    while((getline l < ARGV[5])>0){split(l,a,"\t"); it[a[1]]=a[2]}
    while((getline l < ARGV[6])>0){split(l,a,"\t"); ut[a[1]]=a[2]}
    while((getline l < ARGV[7])>0){split(l,a,"\t"); rp[a[1]]=a[2]; rc[a[1]]=a[3]}
    print "locus_id","chrom","start","end","size","gene_ids","n_genes",
          "promoter_bp","exon_bp","cds_bp","intron_bp","utr_bp","repeat_bp","repeat_classes"
    while((getline l < ARGV[8])>0){
      split(l,a,"\t"); id=a[4];
      ng=split(g[id], gg, ";");
      print id,a[1],a[2],a[3],(a[3]-a[2]),g[id],ng,
            pr[id]+0,ex[id]+0,cd[id]+0,it[id]+0,ut[id]+0,rp[id]+0,rc[id]
    }
    exit
  }' \
  "$OUT/_genes.tsv" "$OUT/_promoter.tsv" "$OUT/_exon.tsv" "$OUT/_cds.tsv" \
  "$OUT/_intron.tsv" "$OUT/_utr.tsv" "$OUT/_repeat.tsv" \
  "$OUT/loci.bed" > "$OUT/locus_genes.tsv"

echo "[s01] done: $(wc -l < "$OUT/locus_genes.tsv") rows -> $OUT/locus_genes.tsv"
head -3 "$OUT/locus_genes.tsv"
