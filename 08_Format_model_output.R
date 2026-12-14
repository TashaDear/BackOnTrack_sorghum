#############################################################
library("dplyr")
library("tibble")
#############################################################
#A) Paths and input
#############################################################

submission   = "submission2"

path         = "/home/tasha/backontrack/"
path_input   = file.path(path, "input")
path_output  = file.path(path, "output")
path_prep    = file.path(path_input, "prepared_data")

rd          <- function(...) readRDS(file.path(...))
mp          <- function(name) rd(path_output, "mean_partition",     paste0(name, "_", submission, ".rds"))
vp          <- function(name) rd(path_output, "variance_partition", paste0(name, "_", submission, ".rds"))
vl          <- function(name, suffix) rd(path_output, "validation", paste0(name, "_", submission, "_", suffix, ".rds"))
sf          <- function(name) rd(path_output, "SFS",                paste0(name, "_", submission, ".rds"))

#############################################################
#B) Functions
#############################################################

trait_recode   <- c(
  "BL"  = "Terminal Branch Length", "GN" = "Grain Number", "GY" = "Grain Yield", "GW"  = "Grain Weight", 
  "DTA" = "Days to Anthesis", "PH" = "Plant Height", "PL"  = "Panicle Length", "FLH" = "Flag Leaf Height")

trait_levels  <- c(# Development and plant architecture
                   "Days to Anthesis", "Flag Leaf Height", "Panicle Length", "Plant Height", "Terminal Branch Length",
                   # Yield and components
                  "Grain Number", "Grain Weight", "Grain Yield",
                   # Grain composition
                  "Amylose", "Cal.g", "Fat", "Protein", "Starch")

prepare_df     <- function(df) { dplyr::mutate(df, trait = dplyr::recode(trait, !!!trait_recode)) }

reorder_traits <- function(df) { df %>% dplyr::mutate(trait = factor(trait, levels = trait_levels)) %>% dplyr::arrange(trait) }
                                
#############################################################
#C) Genotype-level data
#############################################################

quantiles_labels       = rd(path_prep, "prioritized_SNPs_intervals.rds") %>% distinct(CHROM_POS, esm_interval_DA, afreq_ALT)

Missense_list          = rd(path_prep, "Missense_list_v1.rds")

SNPs_missense          = Missense_list[["Missense_AA_df"]] %>%
                         dplyr::filter(AA_info >= 0.8, Degeneracy == "0", !is.na(esm_score)) %>% group_by(CHROM_POS) %>%
                         left_join(quantiles_labels, by = "CHROM_POS") %>%
                         dplyr::mutate(esm_score_DA = if_else(ALT == AA, -esm_score, esm_score))

LDdecay_ext            = rd(path_output, "LDdecay", paste0("LD_prioritized_", submission, ".rds")) %>% do.call(rbind, .) %>%
                         left_join(SNPs_missense, by = c("CHROM", "CHROM_POS")) %>% dplyr::filter(adjustment == "Q+K")
                         
SNPs_freq              = rd(path_output, "LDdecay", paste0("Focus_snps.rds")) 

#############################################################
#D) Passport + PCs + phenotypes
#############################################################

PCs                    = rd(path_prep, "PCA_data.rds")[["x"]] %>% as.data.frame() %>% rownames_to_column("id") %>% dplyr::select(id, PC1, PC2, PC3)

PCs_geno               = rd(path_prep, "PCA_data.rds")

passport               = rd(path_prep, "pheno_and_passport.rds")[["passport"]] %>% left_join(PCs, by = "id")

phenotypes             = rd(path_prep, "Phenotypes.rds") %>% do.call(rbind, .) %>% prepare_df() %>% reorder_traits()

#############################################################
#E) Model output (manuscript)
#############################################################

Mean_partition         = rbind(mp("Mean_partition_PCs"), mp("Mean_partition_PCs_permuted")) %>% prepare_df() %>% dplyr::mutate(approach = "PCs")

Variance_partition     = rbind(vp("Likelihoods_unpermuted_PCs"), vp("Likelihoods_permuted_PCs")) %>% prepare_df()

Variance_components    = vp("Variance_components_unpermuted_PCs") %>% prepare_df()

Validation             = rbind(vl("validation_genetic_cluster", "qgg"), vl("validation_genetic_cluster_permuted", "qgg")) %>% prepare_df()

Validation_MM4LMM      = vl("validation_genetic_cluster", "MM4LMM") %>% prepare_df()

#Main DFE from unfiltered spectra: AA_info >= 0.8 keeps only sites whose major allele is ancestral, emptying the high-frequency half of the SFS
SFS_DFE_marginal       = sf("SFS_marginal_v1_unfiltered")

intervals_df           = Mean_partition %>% distinct(q_interval, esm_interval) %>% as.data.frame()

#############################################################
#F) Supplementary / reviewer feedback
#############################################################

Mean_partition_cluster = mp("Mean_partition_Cluster") %>% prepare_df() %>% dplyr::mutate(approach = "Cluster")

SFS_supp               = list(v1_filtered   = sf("SFS_marginal_v1_filtered"), v1_unfiltered = sf("SFS_marginal_v1_unfiltered"),
                              v2_filtered   = sf("SFS_marginal_v2_filtered"), v2_unfiltered = sf("SFS_marginal_v2_unfiltered"))

#############################################################
#G) Bundle and save
#############################################################

analysis_data          = list(submission = submission,
                              geno       = list("SNPs_missense" = SNPs_missense, 
                                                "LDdecay"       = LDdecay_ext, 
                                                "SNPs_freq"     = SNPs_freq, 
                                                "intervals"     = intervals_df),
                              samples    = list("passport" = passport, "phenotypes" = phenotypes, "PCs_geno" = PCs_geno),
                              models     = list("Mean_partition"      = Mean_partition, 
                                                "Variance_partition"  = Variance_partition,
                                                "Variance_components" = Variance_components, 
                                                "Validation"          = Validation, 
                                                "Validation_MM4LMM"   = Validation_MM4LMM, 
                                                "SFS_DFE_marginal"    = SFS_DFE_marginal),
                              supp       = list("Mean_partition_cluster" = Mean_partition_cluster, "SFS" = SFS_supp))

saveRDS(analysis_data, file.path(path_prep, paste0("analysis_data_", submission, ".rds")))

#############################################################
#############################################################
