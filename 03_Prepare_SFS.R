#############################################################
library("data.table")
library("doParallel")
library("dplyr")
library("fastdfe")
library("foreach")
library("readr")
library("reticulate")
library("SNPRelate")
library("tidyverse")

registerDoParallel(cores= detectCores() - 1)

fd  = load_fastdfe() 
np  = import("numpy")
#############################################################
#A) Paths
#############################################################

submission             = "submission2"

path                   = "/home/tasha/backontrack/"
path_input             = paste0(path, "input/prepared_data/")
path_output            = paste0(path, "output/SFS/")

path_anno              = paste0(path, "input/vcf_annotations/outputs/")
path_ref               = paste0(path, "input/references/version_3/")

vcf_in                 = paste0(path, "input/vcf_annotations/SAP/SAP.imputed_upd.vcf.gz")
GDS_out                = paste0(path, "input/vcf_annotations/SAP/SAP.imputed_upd_biallelic.gds") 

#############################################################
#B) Load data for analysis
#############################################################

esm_scores             = readRDS(paste0(path_input, "esm_scores_all_sites.rds")) 

Missense_list_v1       = readRDS(paste0(path_input, "Missense_list_v1.rds")) 
Missense_list_v2       = readRDS(paste0(path_input, "Missense_list_v2.rds"))  

CDS_snps_v1            = Missense_list_v1[["CDS_df"]]
CDS_snps_v2            = Missense_list_v2[["CDS_df"]]

CDS_AA_snps_v1         = Missense_list_v1[["Missense_AA_df"]] %>%  
                         dplyr::group_by(CHROM_POS) %>% dplyr::filter(dplyr::n_distinct(TRANSCRIPT_ID) == 1) %>% dplyr::ungroup()
                         
CDS_AA_snps_v2         = Missense_list_v2[["Missense_AA_df"]] %>%  
                         dplyr::group_by(CHROM_POS) %>% dplyr::filter(dplyr::n_distinct(TRANSCRIPT_ID) == 1) %>% dplyr::ungroup()
                         
Monomorphic_sites_dist = readRDS(paste0(path_input,"Monomorphic_sites_esm_scores_mean_df.rds")) %>% dplyr::rename(esm_score = esm_score_mean)
                              
#############################################################
#C) Determine target sites
#############################################################

#Filter here
estimate_target_sites  = function(CDS_snps, ver) {
  
vcf                    = paste0(path_anno, "Polymorphic_sites_filtered_", ver, ".vcf.gz")
  
out                    = fd$Parser(n                   = 10,
                                   max_sites           = 100000,
                                   vcf                 = vcf,
                                   fasta               = paste0(path_ref, "Sorghum_bicolor.Sorghum_bicolor_NCBIv3.dna.toplevel.fa.gz"),
                                   gff                 = paste0(path_ref, "Sorghum_bicolor.Sorghum_bicolor_NCBIv3.55.gff3.gz"),
                                   filtrations         = c(fd$SNPFiltration()),
                                   annotations         = c(fd$DegeneracyAnnotation()),
                                   stratifications     = c(fd$DegeneracyStratification()),
                                   target_site_counter = fd$TargetSiteCounter(n_samples = 100000, n_target_sites = 1000000))
  
sfs                    = fd$Parser$parse(out)
  
Ratio                  = sfs$data["neutral"][1, ] / sfs$data["selected"][1, ]
  
P_NS                   = CDS_snps %>% dplyr::filter(Degeneracy %in% "0") %>% distinct(CHROM_POS) %>% count() %>% pull()
  
site_count             = P_NS * 1000 

out                    = list("site_count" = site_count, "Ratio" = Ratio) }

#Run function
target_v1 = estimate_target_sites(CDS_snps_v1, "v1")
target_v2 = estimate_target_sites(CDS_snps_v2, "v2")
                                                                                              
#############################################################
#D) Prepare geno input 
#############################################################   

snpgdsVCF2GDS(vcf_in, GDS_out, method = "biallelic.only") 

geno_file               = snpgdsOpen(GDS_out)

SNPs_position           = snpgdsSNPList(geno_file) %>% as.data.frame() %>% dplyr::mutate(CHROM_POS = paste0(chromosome, sep = "_", position)) 
                      
#Function
recode_genotypes        = function(CDS_AA_snps, Geno, filter_AA = TRUE) {

snps                    = SNPs_position %>% dplyr::filter(CHROM_POS %in% CDS_AA_snps$CHROM_POS) %>% pull(snp.id) 

Geno                    = snpgdsGetGeno(geno_file, snp.id = snps, .snpread=NA, with.id=T, verbose=F)

rownames(Geno$genotype) = Geno$sample.id
colnames(Geno$genotype) = Geno$snp.id
colnames(Geno$genotype) = SNPs_position$CHROM_POS[match(colnames(Geno$genotype), SNPs_position$snp.id)]

Geno                    = Geno$genotype
  
  if (filter_AA) {
    
  AA_subset_df          = CDS_AA_snps %>% dplyr::filter(AA_info >= 0.8)
  
  Geno                  = Geno[, AA_subset_df$CHROM_POS]
  
  } else {
  
  AA_subset_df          = CDS_AA_snps
  
  }
  
  SNPs_recode           = AA_subset_df %>% dplyr::filter(ALT == AA) %>% pull(CHROM_POS) %>% as.character()
  
  Geno_REF              = Geno
  
  Geno_ALT              = 2 - Geno_REF
  
  Geno_DA               = Geno_ALT
  
  SNPs_recode           = intersect(SNPs_recode, colnames(Geno_DA))
  
  Geno_DA[, SNPs_recode]= 2 - Geno_ALT[, SNPs_recode]
  
  Geno_DA  }

#Run function
Geno_DA = list(filtered_v1   = recode_genotypes(CDS_AA_snps_v1, Geno, filter_AA = TRUE),
               filtered_v2   = recode_genotypes(CDS_AA_snps_v2, Geno, filter_AA = TRUE),
               unfiltered_v1 = recode_genotypes(CDS_AA_snps_v1, Geno, filter_AA = FALSE),
               unfiltered_v2 = recode_genotypes(CDS_AA_snps_v2, Geno, filter_AA = FALSE))

#############################################################
#E) Prepare input for SFS
#############################################################   

prepare_sfs             = function(Geno_DA, CDS_AA_snps) {
  
#Derived allele count with one haplotype per line: the lines are inbred, so both copies are (nearly) identical
Allele_freq             = round(colSums(Geno_DA) / 2) %>%
                          tibble::enframe(name = "CHROM_POS", value = "Derived_count") %>%
                          dplyr::mutate(AF = Derived_count / nrow(Geno_DA)) %>%
                          dplyr::left_join(CDS_AA_snps, by = "CHROM_POS") %>%
                          dplyr::mutate(esm_score_polarized = dplyr::if_else(ALT == AA, -esm_score, esm_score))
  
SFS_input               = Allele_freq %>%
                          dplyr::filter(!is.na(AA))
  
sites_4fold             = SFS_input %>% dplyr::filter(Degeneracy == "4")
  
sites_0fold             = SFS_input %>% dplyr::filter(!is.na(esm_score), Degeneracy == "0")
  
quantiles_vec           = quantile(sites_0fold$esm_score_polarized, probs = seq(0, 1, by = 0.1), na.rm = TRUE)
  
names(quantiles_vec)    = seq(0, 1, by = 0.1)

esm_labels              = paste0("[", head(round(quantiles_vec, 1), -1), ", ", tail(round(quantiles_vec, 1), -1),")")
  
SFS_input               = sites_0fold %>%
                          dplyr::mutate(esm_range = cut(esm_score_polarized, breaks = quantiles_vec, labels = esm_labels,
                                        include.lowest = TRUE, right = FALSE)) %>% split(.$esm_range)
  
fullrange               = paste0("[", round(quantiles_vec[1], 1), ", ", round(quantiles_vec[11], 1), "]")
  
SFS_input[[fullrange]]  = sites_0fold %>% dplyr::mutate(esm_range = fullrange)

#Assign monomorphic 0-fold sites to ESM bins with the same quantile edges as the SNPs, so no site falls between bins
mono_range              = cut(Monomorphic_sites_dist$esm_score, breaks = quantiles_vec, labels = esm_labels,
                              include.lowest = TRUE, right = FALSE)

mono_counts             = c(table(mono_range))

mono_counts[fullrange]  = sum(mono_counts)

out                     = list("neu" = sites_4fold, "sel" = SFS_input, "mono" = mono_counts)
  
out }

#Run function
SFS                     = list(filtered_v1   = prepare_sfs(Geno_DA$filtered_v1,   CDS_AA_snps_v1),
                               filtered_v2   = prepare_sfs(Geno_DA$filtered_v2,   CDS_AA_snps_v2),
                               unfiltered_v1 = prepare_sfs(Geno_DA$unfiltered_v1, CDS_AA_snps_v1),
                               unfiltered_v2 = prepare_sfs(Geno_DA$unfiltered_v2, CDS_AA_snps_v2))
                                                                                                                                                      
#############################################################
#F) Make SFS stratefied on evolutionary scores
#############################################################  

prepare_SFS             = function(SFS_input, Target_site, n_lines) {
  
SFS_list                = list()

total_monomorphic_sites = SFS_input[["mono"]][[length(SFS_input[["mono"]])]]

#Neutral target: all 4-fold sites, the same in every bin, as the neutral SFS is the full 4-fold SFS in every bin
Target_site_count_neu   = Target_site[["Ratio"]] * Target_site[["site_count"]]
  
  for (current_range in names(SFS_input[["sel"]])) {
    
    monomorphic_sites         = SFS_input[["mono"]][[current_range]]
    
    Target_site_count_sel_upd = (monomorphic_sites / total_monomorphic_sites) * Target_site[["site_count"]]
    
    #SFS entry k = number of SNPs with k derived alleles among the n_lines haplotypes (projected to n = 20 in 04_Run_SFS.R)
    SFS_sel                   = SFS_input[["sel"]][[current_range]] %>% dplyr::filter(Degeneracy == "0") %>%
                                dplyr::pull(Derived_count) %>% tabulate(nbins = n_lines - 1)
    
    SFS_neu                   = SFS_input[["neu"]] %>% dplyr::filter(Degeneracy == "4") %>% 
                                dplyr::pull(Derived_count) %>% tabulate(nbins = n_lines - 1)
    
    SFS_list[[current_range]][["sel"]] = c(round(Target_site_count_sel_upd), SFS_sel, 0)
    
    SFS_list[[current_range]][["neu"]] = c(round(Target_site_count_neu), SFS_neu, 0) }
  
    SFS_list  }

#Run function
n_lines                 = nrow(Geno_DA$unfiltered_v1)

SFS_upd_list            = list(filtered_v1   = prepare_SFS(SFS$filtered_v1,   target_v1, n_lines),
                               filtered_v2   = prepare_SFS(SFS$filtered_v2,   target_v2, n_lines),
                               unfiltered_v1 = prepare_SFS(SFS$unfiltered_v1, target_v1, n_lines),
                               unfiltered_v2 = prepare_SFS(SFS$unfiltered_v2, target_v2, n_lines))

saveRDS(SFS_upd_list, paste0(path_input, "SFS_input_", submission, ".rds"))

############################################################# 
############################################################# 
