#!/bin/bash
cd /home/siyangming/PlanteccDNADB/eccdnaPipline/run_scripts/eccDatabase/scripts || exit 1
exec python3 /home/siyangming/PlanteccDNADB/eccdnaPipline/run_scripts/eccDatabase/scripts/rebuild_circlemap_candidates.py --workers 7 --threads 8 --sort-mem 256M >> /home/siyangming/PlanteccDNADB/eccDNA_results/_circlemap_candidates_20261219/rebuild.log 2>&1
