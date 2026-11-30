#!/bin/bash
#SBATCH --partition short
#SBATCH -N 1
#SBATCH -c 20
#SBATCH --account=backontrack
#SBATCH -t 4-00:00:00
#SBATCH --mem=200g
#SBATCH --job-name WP3_MSA_polymorphic 
#############################################################
#curl -O https://ftp.ebi.ac.uk/ensemblgenomes/pub/plants/release-55/variation/vep/sorghum_bicolor_vep_55_Sorghum_bicolor_NCBIv3.tar.gz
#############################################################
source /home/tasha/miniconda3/etc/profile.d/conda.sh

#Paths
GFF_FILE="/home/tasha/sorghum_vep/data/references/Sorghum_bicolor.Sorghum_bicolor_NCBIv3.55.gff3.gz"
FA_FILE="/home/tasha/sorghum_vep/data/references/Sorghum_bicolor.Sorghum_bicolor_NCBIv3.dna.toplevel.fa"

#Input 
PATH_MSA="/home/tasha/backontrack/input/MSA/"
PATH_SAP="/home/tasha/backontrack/input/SAP/"

#Output
PATH_MSA_out="/home/tasha/backontrack/input/vcf_annotations/MSA/"
PATH_SAP_out="/home/tasha/backontrack/input/vcf_annotations/SAP/"
PATH_out="/home/tasha/backontrack/input/vcf_annotations/outputs/"

#############################################################
#A) Prepare SAP file
#############################################################

conda activate vcf_bcf

#1) Update chromosome field
bcftools annotate \
  --rename-chrs <(bcftools view -h "${PATH_SAP}SAP.imputed.vcf.gz" \
                  | grep '^##contig' \
                  | sed -E 's/##contig=<ID=([^,>]+).*/\1/' \
                  | awk '{new=$1; sub(/^Chr0*/, "", new); print $1 "\t" new}') \
  "${PATH_SAP}SAP.imputed.vcf.gz" \
  -Oz -o "${PATH_SAP_out}SAP.imputed_upd.vcf.gz"
  
#index
tabix -p vcf -f "${PATH_SAP_out}SAP.imputed_upd.vcf.gz"

#2) Extract chromosome and start/end positions for exons and CDS
gzip -dc "${GFF_FILE}" | awk -F '\t' '$3 == "CDS"  {print $1 "\t" $4 "\t" $5}' > "${PATH_SAP_out}CDS_positions.txt"

#3) Filter SAP -> keep sites in CDS
bcftools view -R "${PATH_SAP_out}CDS_positions.txt" \
"${PATH_SAP_out}SAP.imputed_upd.vcf.gz" \
-Oz -o "${PATH_SAP_out}SAP.imputed_upd_CDS.vcf.gz"

#index
tabix -p vcf -f "${PATH_SAP_out}SAP.imputed_upd_CDS.vcf.gz"

#3) Make file of canonical isoforms
zgrep 'tag=Ensembl_canonical' "${GFF_FILE}" |
awk -F'\t' '{
  match($9, /transcript_id=([^;]+)/, a)
  if(a[1] != "") print a[1]
}' > "${PATH_out}canonical_transcripts.txt"

#############################################################
#B) Prepare MSA file
#############################################################

#1) Filter MSA -> keep sites in CDS
bcftools view \
-R "${PATH_SAP_out}CDS_positions.txt" \
"${PATH_MSA}full_msa.vcf.gz" \
-Oz -o "${PATH_MSA_out}MSA_CDS.vcf.gz" 

bcftools index "${PATH_MSA_out}MSA_CDS.vcf.gz"

#############################################################
