#!/bin/bash
#SBATCH --partition short
#SBATCH -N 1
#SBATCH -c 20
#SBATCH --account=backontrack
#SBATCH -t 4-00:00:00
#SBATCH --mem=200g
#SBATCH --job-name WP3_poly_v1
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

OUTGROUPS="Zea_mays_1,Erianthus_rufipilus" 

#############################################################
#A) Prepare SAP file
#############################################################

conda activate vcf_bcf

#############################################################
#B) Prepare MSA file
#############################################################

#2) Remove outgroups not needed for the analysis
bcftools view \
-s "${OUTGROUPS}" \
-i 'GT[0]!="." && GT[1]!="."' \
"${PATH_MSA_out}MSA_CDS.vcf.gz" \
-Oz -o "${PATH_MSA_out}MSA_CDS_outgroups_v1.vcf.gz" 

#3) Trim alleles  
bcftools view \
--threads 20 \
--trim-alt-alleles \
-Ou "${PATH_MSA_out}MSA_CDS_outgroups_v1.vcf.gz" | \
bcftools annotate \
-x ^FORMAT/GT \
-Oz -o "${PATH_MSA_out}MSA_CDS_outgroups_trimmed_v1.vcf.gz"

#4) Filter out multiallelic sites and indels in ALT or REF
bcftools view \
  --threads 20 \
  --max-alleles 2 \
  --exclude-types indels \
  --exclude 'ALT="*" || strlen(REF) > 1' \
  -Ou "${PATH_MSA_out}MSA_CDS_outgroups_trimmed_v1.vcf.gz" | \
bcftools annotate \
  -x 'FORMAT,^FORMAT/GT' \
  -Oz -o "${PATH_MSA_out}MSA_CDS_outgroups_trimmed_no_indels_v1.vcf.gz"
  
#index
tabix -p vcf -f "${PATH_MSA_out}MSA_CDS_outgroups_trimmed_no_indels_v1.vcf.gz"

#5) Find intersection of sites between MSA and SAP (by position, so sites where both outgroups carry REF are kept)
bcftools isec -c all -O z -p "${PATH_MSA_out}intersected_temp_part1" \
"${PATH_MSA_out}MSA_CDS_outgroups_trimmed_no_indels_v1.vcf.gz" \
"${PATH_SAP_out}SAP.imputed_upd_CDS.vcf.gz"

#Rename vcf file, 0003 -> records in SAP, sites shared with MSA 
cp "${PATH_MSA_out}intersected_temp_part1/0003.vcf.gz" "${PATH_SAP_out}SAP.imputed_upd_CDS_filtered_v1.vcf.gz"

#index
tabix -p vcf -f "${PATH_SAP_out}SAP.imputed_upd_CDS_filtered_v1.vcf.gz"

#############################################################
#C) Merge MSA with SAP
#############################################################

#1) Merge with SAP
bcftools merge \
--threads 20 \
--missing-to-ref \
"${PATH_MSA_out}MSA_CDS_outgroups_trimmed_no_indels_v1.vcf.gz" \
"${PATH_SAP_out}SAP.imputed_upd_CDS_filtered_v1.vcf.gz" \
-O z -o "${PATH_MSA_out}MSA_merged_SAP_v1.vcf.gz"

#2) Filter out all sites that are multiallelic 
bcftools view \
--threads 20 \
--max-alleles 2 \
-Oz \
-o "${PATH_MSA_out}MSA_merged_SAP_biallelic_v1.vcf.gz" \
"${PATH_MSA_out}MSA_merged_SAP_v1.vcf.gz"

# Index
tabix -p vcf -f "${PATH_MSA_out}MSA_merged_SAP_biallelic_v1.vcf.gz"

#############################################################
#D) Annotate merged vcf
#############################################################

conda activate R_env

R CMD BATCH --max-ppsize=500000 Annotate_fastDFE_MSA_v1.R

#############################################################
#E) Prepare file with polymorphic sites
#############################################################

conda activate vcf_bcf

#1) Index file
tabix -p vcf -f "${PATH_MSA_out}MSA_merged_SAP_biallelic_deg_AA_v1.vcf.gz"

#2) Identify polymorphic sites
bcftools isec -O z -p "${PATH_MSA_out}intersected_temp_part2" \
"${PATH_MSA_out}MSA_merged_SAP_biallelic_deg_AA_v1.vcf.gz" \
"${PATH_SAP_out}SAP.imputed_upd_CDS_filtered_v1.vcf.gz"

#rename file, records from Ingroups, sites shared by SAP (filtered)
cp "${PATH_MSA_out}intersected_temp_part2/0002.vcf.gz" "${PATH_out}Polymorphic_sites_v1.vcf.gz"

#3) Filter out outgroups
bcftools view \
    -s "^${OUTGROUPS}" \
    "${PATH_out}Polymorphic_sites_v1.vcf.gz" \
    -Oz -o "${PATH_out}Polymorphic_sites_filtered_v1.vcf.gz"
    
#index
tabix -p vcf -f "${PATH_out}Polymorphic_sites_filtered_v1.vcf.gz"

#4) Annotate file
bcftools csq -f "${FA_FILE}" \
-g "${GFF_FILE}" \
"${PATH_out}Polymorphic_sites_filtered_v1.vcf.gz" \
-o "${PATH_out}Polymorphic_sites_filtered_annotated_v1.vcf.gz" \
-O z

#index
tabix -p vcf -f "${PATH_out}Polymorphic_sites_filtered_annotated_v1.vcf.gz"

#5) Create txt file (annotations for ingroups, biallelic, CDS)
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT\t%INFO/Degeneracy\t%INFO/AA\t%INFO/AA_info\t%INFO/BCSQ\n' \
"${PATH_out}Polymorphic_sites_filtered_annotated_v1.vcf.gz" | \
awk -F'\t' -v OFS='\t' '
BEGIN {
  while ((getline id < "'"${PATH_out}canonical_transcripts.txt"'") > 0)
    canonical[id] = 1
}
{
  pmaj="NA"

  if($7 ~ /p_major_ancestral/) {
    match($7, /'\''p_major_ancestral'\''[ ]*:[ ]*([0-9.eE+-]+)/, arr)
    if(arr[1] != "") pmaj=arr[1]
  }

  n = split($8, consequences, ",")

  for(i=1; i<=n; i++) {
    m = split(consequences[i], bcsq, "|")

    if(m >= 3 && canonical[bcsq[3]]) {
      print $1,$2,$3,$4,$5,$6,pmaj,
            bcsq[1],bcsq[2],bcsq[3],bcsq[4],bcsq[5],bcsq[6]
      break
    }
  }
}' > "${PATH_out}Polymorphic_sites_filtered_annotated_final_v1.txt"

#############################################################
#F) Prepare data for sharing
#############################################################

#1) Intersect
bcftools isec \
  -n=2 \
  -w1 \
  -Oz \
  -o "${PATH_MSA_out}MSA_CDS_polymorphic_sites_v1.vcf.gz" \
  "${PATH_MSA_out}MSA_CDS_outgroups_trimmed_no_indels_v1.vcf.gz" \
  "${PATH_SAP_out}SAP.imputed_upd_CDS.vcf.gz"
  
#2) Prepare output file
bcftools query -l "${PATH_MSA_out}MSA_CDS_polymorphic_sites_v1.vcf.gz" | \
paste -sd'\t' - | \
sed 's/^/CHROM\tPOS\tREF\tALT\t/' \
> "${PATH_out}MSA_CDS_polymorphic_sites_final_v1.txt"

#Append
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' \
"${PATH_MSA_out}MSA_CDS_polymorphic_sites_v1.vcf.gz" \
>> "${PATH_out}MSA_CDS_polymorphic_sites_final_v1.txt"

#############################################################
