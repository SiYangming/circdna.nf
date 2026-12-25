#!/bin/bash
set -uo pipefail
PIPE=/home/siyangming/PlanteccDNADB/eccdnaPipline
REPO=/home/siyangming/PublicDB/AmpliconArchitect/data_repo
SIF=${SIF:-docker://quay.io/biocontainers/ampliconsuite:1.6.2--pyh109da93_0}
for ref in Amaranthus_palmeri_hap2 Tragopogon_porrifolius_hap1 Tragopogon_porrifolius_hap2; do
  D=$REPO/$ref
  cd $D || exit 1
  echo "[$(date +%H:%M:%S)] $ref access"
  apptainer exec "$SIF" cnvkit.py access $ref.fa -o access.bed > $PIPE/run_scripts/logs/cnn_$ref.log 2>&1
  echo "[$(date +%H:%M:%S)] $ref reference"
  apptainer exec "$SIF" cnvkit.py reference -f $ref.fa -t access.bed -o ${ref}_cnvkit_filtered_ref.cnn >> $PIPE/run_scripts/logs/cnn_$ref.log 2>&1
  grep -E "Wrote .*cnn" $PIPE/run_scripts/logs/cnn_$ref.log | tail -1
done
echo CNN_DONE
