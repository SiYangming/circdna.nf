#!/bin/bash
cd /home/siyangming/PlanteccDNADB || exit 1
source /home/siyangming/miniforge3/etc/profile.d/conda.sh
conda activate base
PIPE=/home/siyangming/PlanteccDNADB/eccdnaPipline
nextflow run ./eccdnaPipline/main.nf \
  --input $PIPE/samplesheets/aa_Tragopogon_porrifolius.csv \
  --input_format FASTQ \
  --circle_identifier ampliconarchitect \
  --genome Tragopogon_porrifolius_hap1 \
  --fasta_base_path /home/siyangming/PublicDB/reference \
  --reference_build Tragopogon_porrifolius_hap1 \
  --aa_data_repo /home/siyangming/PublicDB/AmpliconArchitect/data_repo \
  --mosek_license_dir $PIPE/run_scripts/mosek \
  --use_csi_index true \
  --skip_trimming true --skip_qc true \
  --outdir /home/siyangming/PlanteccDNADB/eccDNA_results/_AA/Tragopogon_porrifolius_hap1 \
  -profile server,apptainer \
  -c ./eccdnaPipline/conf/slurm_apptainer_cmnode.config \
  -resume 62963a4e-7f53-431f-ac55-95ff7af6ae04 \
  -work-dir /home/siyangming/PlanteccDNADB/work/aa_Tragopogon_porrifolius_hap1_slurm \
  > $PIPE/run_scripts/logs/aa_Tragopogon_porrifolius_hap1_resume.log 2>&1
echo "EXIT:$?" >> $PIPE/run_scripts/logs/aa_Tragopogon_porrifolius_hap1_resume.log
