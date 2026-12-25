#!/bin/bash
set -euo pipefail
REPO=/home/siyangming/PublicDB/AmpliconArchitect/data_repo
SIF=/home/siyangming/.apptainer-cache/community-cr-prod.seqera.io-docker-registry-v2-blobs-sha256-37-37671219cfd244eb9b33db9345d3543ffd83037419a1c57f4648aace493ec2c2-data.img
R=/home/siyangming/PublicDB/reference
declare -A FASTA
FASTA[Amaranthus_palmeri_hap1]="$R/Amaranthus_palmeri/Amaranthus_palmeri_hap1_v01.fa.gz"
FASTA[Amaranthus_palmeri_hap2]="$R/Amaranthus_palmeri/Amaranthus_palmeri_hap2_v01.fa.gz"
FASTA[Tragopogon_porrifolius_hap1]="$R/Tragopogon_porrifolius/Tragopogon_porrifolius_hap1.1.fa.gz"
FASTA[Tragopogon_porrifolius_hap2]="$R/Tragopogon_porrifolius/Tragopogon_porrifolius_hap2.1.fa.gz"
for ref in Amaranthus_palmeri_hap1 Amaranthus_palmeri_hap2 Tragopogon_porrifolius_hap1 Tragopogon_porrifolius_hap2; do
  d=$REPO/$ref; mkdir -p $d
  echo "[$(date +%H:%M:%S)] $ref decompress"
  if [ ! -s $d/$ref.fa ]; then gunzip -c "${FASTA[$ref]}" > $d/$ref.fa; fi
  echo "[$(date +%H:%M:%S)] $ref faidx"
  apptainer exec "$SIF" samtools faidx $d/$ref.fa
  cp -f $d/$ref.fa.fai $d/${ref}_noAlt.fa.fai
  for b in centromere conserved wgexclude segdup genes exons oncogene; do : > $d/${ref}_${b}.bed; done
  { echo $ref.fa; echo $ref.fa.fai; echo ${ref}_noAlt.fa.fai; for b in centromere conserved wgexclude segdup genes exons oncogene; do echo ${ref}_${b}.bed; done; } > $d/file_list.txt
  echo "[$(date +%H:%M:%S)] $ref done: $(ls $d | wc -l) files"
done
echo BUILD_DONE
