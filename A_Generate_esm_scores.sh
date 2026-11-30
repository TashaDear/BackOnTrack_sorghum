#!/bin/bash
#SBATCH --partition short
#SBATCH -N 1
#SBATCH -c 20
#SBATCH --account=QGG_plants
#SBATCH -t 3-00:00:00
#SBATCH --mem=200g
#SBATCH --job-name WP3_esm_scores
#############################################################
source /home/tasha/miniconda3/etc/profile.d/conda.sh

#Activate environment (with python)
conda activate vcf_bcf

#Start time
start=$(date +%s)

#Paths
ESM="/home/tasha/sorghum_vep/data/analysis/tools/esm/esm-variants/"
DIR="/home/tasha/sorghum_vep/data/analysis/MSA_SAP_v3/ESM_scores/"
FASTA="/home/tasha/sorghum_vep/data/references/Sorghum_bicolor.Sorghum_bicolor_NCBIv3.pep.all.fa.gz"

#############################################################
#Part A) Prepare fasta file
#############################################################

#Format the fasta file
zcat "${FASTA}" | \
awk '/^>/ {print ""; printf ">%s\n", substr($0, 2, index($0, " ") - 2)} !/^>/ {print}' > "${DIR}Sorghum_formatted.fasta"

#############################################################
#Part B) Generate esm scores
#############################################################
#Generate esm scores
python3 "${ESM}esm_score_missense_mutations.py" \
--model-name esm2_t36_3B_UR50D \
--input-fasta-file "${DIR}Sorghum_formatted.fasta" \
--output-csv-file "${DIR}Sorghum_esm_scores.csv"

#############################################################
end=$(date +%s)
duration=$((end - start))
echo "Script duration: ${duration} seconds"
#############################################################