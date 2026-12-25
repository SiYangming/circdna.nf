#!/bin/bash
cd /home/siyangming/PlanteccDNADB || exit 1
source /home/siyangming/miniforge3/etc/profile.d/conda.sh
conda activate base
PIPE=/home/siyangming/PlanteccDNADB/eccdnaPipline
LOG=$PIPE/run_scripts/logs/aa_run.log
for ref in Tragopogon_porrifolius_hap1 Tragopogon_porrifolius_hap2; do
  echo "[$(date)] ==== START AA $ref" >> $LOG
  nextflow run ./eccdnaPipline/main.nf \
    --input $PIPE/samplesheets/aa_Tragopogon_porrifolius.csv \
    --input_format FASTQ \
    --circle_identifier ampliconarchitect \
    --genome $ref \
    --fasta_base_path /home/siyangming/PublicDB/reference \
    --reference_build $ref \
    --aa_data_repo /home/siyangming/PublicDB/AmpliconArchitect/data_repo \
    --mosek_license_dir $PIPE/run_scripts/mosek \
    --use_csi_index true \
    --skip_trimming true \
    --skip_qc true \
    --outdir /home/siyangming/PlanteccDNADB/eccDNA_results/_AA/$ref \
    -profile server,apptainer \
    -c ./eccdnaPipline/conf/slurm_apptainer_cmnode.config \
    -work-dir /home/siyangming/PlanteccDNADB/work/aa_${ref}_slurm \
    > $PIPE/run_scripts/logs/aa_${ref}.log 2>&1
  echo "[$(date)] ==== END AA $ref rc=$?" >> $LOG
done
echo "[$(date)] AA_DONE" >> $LOG
