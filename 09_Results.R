#############################################################
library("dplyr")
library("data.table")
library("ellipse")
library("emmeans")
library("factoextra")
library("ggpubr")
library("ggsignif") 
library("gridExtra")
library("ggExtra")
library("mgcv")
library("multcomp")
library("readr")
library("rlang")  
library("viridis")
library("tidyverse")
library("SNPRelate")
library("tibble")
library("tidyr")
library("RColorBrewer")
library("tidygam")
library("tidymv")
library("patchwork")
library("scales")
library("writexl")
#############################################################
#A) Paths and input
#############################################################

set.seed(0)

submission             = "submission2"
path                   = "/home/tasha/backontrack/"
path_input             = paste0(path, "input/prepared_data/")
path_figures           = paste0(path, "results/figures/submission2/")
path_tables            = paste0(path, "results/tables/submission2/")
path_vcf               = paste0(path, "input/vcf_annotations/")
path_MSA               = paste0(path_vcf, "MSA/") 

viridis_colors         = viridis(10)
spectral_colors        = brewer.pal(11, "Spectral")

alpha_level            = 0.05  
n_tests                = 10     

#############################################################
#B) Load data
#############################################################

dat                     = readRDS("/home/tasha/backontrack/input/prepared_data/analysis_data_submission2.rds")

#Genotype-level data
SNPs_missense           = dat$geno$SNPs_missense
LDdecay_ext             = dat$geno$LDdecay
intervals_df            = dat$geno$intervals
SNPs_freq               = dat$geno$SNPs_freq

#Samples
passport                = dat$samples$passport
phenotypes              = dat$samples$phenotypes
PCs_geno                = dat$samples$PCs_geno

#Model output (manuscript)
Mean_partition          = dat$models$Mean_partition
Variance_partition      = dat$models$Variance_partition
Variance_components     = dat$models$Variance_components
Validation              = dat$models$Validation
SFS_DFE_marginal        = dat$models$SFS_DFE_marginal

#Supplementary / reviewer feedback
Validation_MM4LMM       = dat$model$Validation_MM4LMM
Mean_partition_cluster  = dat$supp$Mean_partition_cluster

SFS_DFE_marginal_uf_v1  = dat$supp$SFS$v1_filtered[["DFE_dis"]] %>%
                          dplyr::mutate(outgroup = "Erianthus rufipilus; Zea mays", version = "v1",
                                        filtering = "Major allele ancestral probability >= 0.8")

SFS_DFE_marginal_f_v1  = dat$supp$SFS$v1_unfiltered[["DFE_dis"]] %>%
                          dplyr::mutate(outgroup = "Erianthus rufipilus; Zea mays", version = "v1",
                                        filtering = "Unfiltered")

SFS_DFE_marginal_uf_v2 = dat$supp$SFS$v2_filtered[["DFE_dis"]] %>%
                          dplyr::mutate(outgroup = "Erianthus rufipilus; Eremochloa ophiuroides", version = "v2",
                                        filtering = "Major allele ancestral probability >= 0.8")

SFS_DFE_marginal_f_v2  = dat$supp$SFS$v2_unfiltered[["DFE_dis"]] %>%
                          dplyr::mutate(outgroup = "Erianthus rufipilus; Eremochloa ophiuroides", version = "v2",
                                        filtering = "Unfiltered")
                                        
SFS_DFE_marginal_ext   = dplyr::bind_rows(SFS_DFE_marginal_uf_v1, SFS_DFE_marginal_f_v1, SFS_DFE_marginal_uf_v2, SFS_DFE_marginal_f_v2)

#Evolutionary scores all missense sites
esm_scores              = readRDS(paste0(path_input, "Missense_list_v1.rds"))[["esm_scores"]] 

SNPs_used               = readRDS(paste0(path_input, "Missense_list_v1.rds"))[["Missense_AA_df"]] %>% 
                          dplyr::filter(AA_info >= 0.8, (Degeneracy == "0" & !is.na(esm_score)) | Degeneracy == "4") %>%
                          dplyr::group_by(CHROM_POS) %>%
                          dplyr::filter(dplyr::n_distinct(TRANSCRIPT_ID) == 1) %>%
                          dplyr::ungroup()

outgroups               = fread(paste0(path_MSA, "MSA_outgroups_intersect.txt"), col.names = c("CHROM", "POS", "REF", "ALT", "Zea", "Erianthus")) %>%
                          as.data.frame() %>% dplyr::mutate(CHROM_POS = paste0(CHROM, "_", POS))

#############################################################
#C) Functions
#############################################################

trait_recode           <- c("BL"  = "Terminal Branch Length", "GN" = "Grain Number", "GY" = "Grain Yield", "GW"  = "Grain Weight", 
                            "DTA" = "Days to Anthesis", "PH" = "Plant Height", "PL"  = "Panicle Length", "FLH" = "Flag Leaf Height")

trait_levels           <- c(#Development and plant architecture
                            "Days to Anthesis", "Flag Leaf Height", "Panicle Length", "Plant Height", "Terminal Branch Length",
                            #Yield and components
                            "Grain Number", "Grain Weight", "Grain Yield",
                            #Grain composition
                            "Amylose", "Cal.g", "Fat", "Protein", "Starch")

reorder_traits         <- function(df) { df %>% dplyr::mutate(trait = factor(trait, levels = trait_levels)) %>% dplyr::arrange(trait) }

prepare_df             <- function(df) { dplyr::mutate(df, trait = dplyr::recode(trait, !!!trait_recode)) }

reorder_traits         <- function(df) { df %>% dplyr::mutate(trait = factor(trait, levels = trait_levels)) %>% dplyr::arrange(trait) }

traits_subset          <- c("Days to Anthesis", "Panicle Length", "Terminal Branch Length", "Grain Number", "Grain Weight", "Grain Yield")

#############################################################
#Figures and tables 
#############################################################         
#############################################################
#D) PCA plots
#############################################################

PCA_cluster_plot        = passport %>% 
                          ggplot(aes(x = PC1, y = PC2)) +
                          geom_point(aes(color = as.factor(K.Cluster)), size = 1.5, alpha = 1) +
                          labs(color = "Genetic cluster       ",
                               x = sprintf("PC1 (%.2f%%)", (PCs_geno$sdev[1]^2 / sum(PCs_geno$sdev^2) * 100)),
                               y = sprintf("PC2 (%.2f%%)", (PCs_geno$sdev[2]^2 / sum(PCs_geno$sdev^2) * 100))) +
                          theme_bw() + 
                          theme(legend.position      = c(0.05, 0.025),      
                                legend.justification = c("left", "bottom"),
                                legend.background    = element_rect(fill = alpha("white", 0.8), color = "black", linewidth = 0.5),
                                legend.title         = element_text(size = 9, face = "bold"),
                                legend.text          = element_text(size = 8)) +
                          scale_color_viridis_d(option = "D") +
                          ylim(-1500, 1000) + xlim(-1250, 1250) +
                          guides(color = guide_legend(nrow = 2))    
                          
#############################################################
#E) Phenotypes plot
#############################################################
 
phenotypes              = phenotypes %>% dplyr::filter(!trait %in% c("Plant Height"), !is.na(phenotype))

Pheno_plot              = ggplot(phenotypes, aes(x = phenotype)) +
                          geom_histogram(bins = 50, fill = "lightgrey", color = "black", alpha = 0.6) +
                          facet_wrap(~ trait, ncol = 4, nrow = 3, scales = "free_x") +
                          theme_bw() + labs(y = "Frequency", x = "") +
                          theme(axis.text.x = element_text(angle = 45, hjust = 1))
                          
Pheno_plot              = ggpubr::ggarrange(Pheno_plot, nrow = 1, ncol = 1, labels = c("A"))                          
                                                                                           
#############################################################
#F) Mean partition
#############################################################

color_to_use            = viridis_colors[3]

Mean_partition_upd      = Mean_partition %>% dplyr::mutate(zscore = effect / se)

Mean_part_pempirical    = Mean_partition_upd %>% dplyr::group_by(trait, q_interval) %>%
                         dplyr::summarise(observed_zscore = zscore[permuted == "no"][1],
                                          n               = sum(permuted == "yes"),
                                          r               = if (observed_zscore >= 0) { sum(zscore[permuted == "yes"] >= observed_zscore)
                                                                               } else { sum(zscore[permuted == "yes"] <= observed_zscore) },
                                          p_empirical     = (r + 1) / (n + 1), .groups = "drop")

Mean_part_combined      = Mean_partition_upd %>% 
                          dplyr::left_join(Mean_part_pempirical, by = c("trait", "q_interval")) %>%
                          dplyr::mutate(significance = 
                                        dplyr::case_when(permuted == "yes"                                         ~ "permuted",
                                                         sig <= alpha_level & p_empirical <= alpha_level / n_tests ~ "sig. (Bonferroni)",
                                                         sig <= alpha_level & p_empirical <= alpha_level           ~ "sig.",
                                                        .default                                                  = "nonsig."),
                                       significance = factor(significance, levels = c("permuted", "nonsig.", "sig.", "sig. (Bonferroni)")),
                                       esm_start    = as.numeric(stringr::str_extract(esm_interval, "(?<=\\[)[^,]+")),
                                       esm_interval = forcats::fct_reorder(esm_interval, esm_start, .fun = min),
                                       analysis     = "Mean partition")

Mean_part_combined     = Mean_part_combined %>%
                         dplyr::bind_rows(dplyr::slice(., 1) %>%
                         dplyr::mutate(significance = factor("sig. (Bonferroni)", levels = levels(significance)), zscore  = NA_real_)) %>%
                         reorder_traits() %>% dplyr::filter(trait != "Plant Height")
                         
Mean_part_combined_sub = Mean_part_combined %>% 
                         dplyr::filter(trait %in% traits_subset) %>% dplyr::bind_rows(dplyr::slice(., 1) %>%
                         dplyr::mutate(significance = factor("sig. (Bonferroni)", levels = levels(significance)), zscore  = NA_real_))

#Function for figure                                         
Mean_binned_plot_func  <- function(data, ncol, nrow = NULL) {

                          ggplot(data, aes(x = esm_interval, y = zscore)) +
                          geom_point(data = filter(data, significance == "permuted"), aes(shape = significance),
                                                   color = "grey60", fill = NA, size = 1, stroke = 0.5, alpha = 0.5) +
                          geom_point(data = filter(data, significance == "nonsig."), aes(shape = significance),
                                                   color = color_to_use, fill = NA, size = 1.3, stroke = 1.2) +
                          geom_point(data = filter(data, significance == "sig."), aes(shape = significance),
                                                   color = color_to_use, fill = color_to_use, size = 4, stroke = 0.2) +
                          geom_point(data = filter(data, significance == "sig. (Bonferroni)"), aes(shape = significance),
                                                   color = color_to_use, fill = color_to_use, size = 4, stroke = 0.2) +
                          geom_line(data = filter(data, permuted == "no"), aes(group = trait),
                                                   color = "black", linewidth = 0.4, alpha = 0.6) +
                          geom_hline(yintercept = c(-1.96, 1.96), linetype = "dashed", color = "red", linewidth = 0.5) +
                          facet_wrap(~ trait, ncol = ncol, nrow = nrow) +
                          theme_bw() +
                          theme(legend.position   = "bottom",
                                legend.title      = element_text(size = 10, face = "bold"),
                                legend.background = element_rect(fill = alpha("white", 0.8), color = "black"),
                                legend.box        = "vertical",
                                legend.spacing.x  = unit(6, "mm"),
                                plot.title        = element_text(size = 12, hjust = 0.5),
                                strip.text        = element_text(size = 10),
                                axis.text         = element_text(size = 10),
                                axis.text.x       = element_text(angle = 90, hjust = 1, vjust = 0.5),
                                legend.key        = element_rect(fill = "transparent", color = NA)) +
                           scale_shape_manual(name   = "Empirical p-value ",
                                              values = c("permuted" = 1, "nonsig." = 21, "sig." = 21, "sig. (Bonferroni)" = 23),
                                              breaks = c("permuted", "nonsig.", "sig.", "sig. (Bonferroni)"),
                                              labels = c("Permuted", "P-value > 0.05", "P-value < 0.05", "P-value < 0.005")) +
                           guides(shape = guide_legend(override.aes = list(size   = c(2, 2, 4, 5),
                                                                           fill   = c(NA, NA, "grey", "grey"),
                                                                           color  = c("grey60", "grey", "grey", "grey"),
                                                                           stroke = c(0.5, 1.2, 0.2, 0.2)))) +
                          labs(y = "Average effect of\nprioritized variants", x = "") + scale_x_discrete(drop = TRUE) }
                          
#Plots
Mean_binned_plot        = Mean_binned_plot_func(Mean_part_combined, ncol = 4, nrow = 3)
Mean_binned_plot_sub    = Mean_binned_plot_func(Mean_part_combined_sub, ncol = 3, nrow = 2)
                 
#Table
Mean_part_table         = Mean_part_combined %>% dplyr::rename(p_wald = sig) %>% 
                          dplyr::select(c("trait", "esm_interval", "effect", "se", "p_wald", "p_empirical", "permuted")) %>%
                          dplyr::mutate(across(where(is.numeric), ~ signif(., 5)), "analysis" = "Mean partition") 
                                            
#Figure (Reviewer response)                                                                                
Mean_partition_PC       = Mean_partition %>% 
                          dplyr::filter(permuted == "no") %>% 
                          dplyr::mutate(zscore = effect/se) %>% 
                          dplyr::select(c("trait", "esm_interval", "zscore", "approach"))
                         
Mean_partition_cluster  = Mean_partition_cluster %>% 
                          dplyr::mutate(zscore = effect/se) %>%
                          dplyr::select(c("trait", "esm_interval", "zscore", "approach")) 


comparison              = dplyr::inner_join(Mean_partition_PC      %>% dplyr::select(trait, esm_interval, zscore_PC      = zscore),
                                            Mean_partition_cluster %>% dplyr::select(trait, esm_interval, zscore_cluster = zscore),
                                            by = c("trait", "esm_interval"), relationship = "one-to-one") %>% reorder_traits() %>%
                          dplyr::filter(trait != "Plant Height")

cor_df                  = comparison %>%
                          dplyr::group_by(trait) %>%
                          dplyr::summarise(r = cor(zscore_PC, zscore_cluster, use = "complete.obs"), .groups = "drop") %>%
                          dplyr::mutate(label = paste0("r = ", round(r, 2))) %>% reorder_traits() %>%
                          dplyr::filter(trait != "Plant Height")

PC_cluster_plot         = ggplot(comparison, aes(x = zscore_cluster, y = zscore_PC)) +
                          geom_hline(yintercept = 0, colour = "grey80") +
                          geom_vline(xintercept = 0, colour = "grey80") +
                          geom_abline(slope = 1, intercept = 0, linetype = "dashed", colour = "grey50") +
                          geom_point(colour = viridis_colors[3], size = 2.5, alpha = 0.85) +
                          geom_text(data = cor_df, aes(label = label), x = -Inf, y = Inf, 
                                    hjust = -0.1, vjust = 1.5, inherit.aes = FALSE, size = 3.5) +
                          facet_wrap(~ trait, ncol = 4, nrow = 3)  +
                          labs(x = "Z-scores (cluster approach)", y = "Z-scores (PC approach)") +
                          theme_bw() +
                          theme(panel.grid.minor = element_blank(), strip.background = element_blank())                                                                          
#############################################################
#G) Variance partition (likelihood)
#############################################################

esm_order              = c("[-12.8, -5.5)", "[-5.5, -4.5)", "[-4.5, -3.9)", "[-3.9, -3.3)", "[-3.3, -2.8)",
                           "[-2.8, -2.1)",  "[-2.1, -1)", "[-1, 1.1)", "[1.1, 3)", "[3, 9.2)")

color_to_use            = viridis_colors[7]

M0_df                   = Variance_partition %>% dplyr::filter(model == "M0", permuted == "no") %>% dplyr::select(trait, M0_llik = llik)

LLRs_combined           = Variance_partition %>% 
                          dplyr::left_join(M0_df, by = "trait") %>%
                          dplyr::mutate(LLR_diff     = 2 * (llik - M0_llik), 
                                        pval_chisq   = dplyr::if_else(permuted == "no", 
                                                       stats::pchisq(LLR_diff, df = 1, lower.tail = FALSE), NA_real_),
                                        pval_mixture = dplyr::if_else(permuted == "no", 
                                                       dplyr::if_else(LLR_diff > 0,0.5 * stats::pchisq(LLR_diff, df = 1, lower.tail = FALSE),1),                                                              NA_real_),
                                        permutation  = dplyr::if_else(permuted == "no", "none", permutation), analysis = "Variance partition")

LLRs_pempirical         = LLRs_combined %>%
                          dplyr::group_by(trait, q_interval) %>%
                          dplyr::summarise(observed_LLR = LLR_diff[permuted == "no"][1],
                                           r            = sum(LLR_diff[permuted == "yes"] >= observed_LLR, na.rm = TRUE),
                                           n            = sum(permuted == "yes"),
                                           p_empirical  = (r + 1) / (n + 1), .groups = "drop")

Var_part_combined       = LLRs_combined %>%
                          dplyr::left_join(LLRs_pempirical, by = c("trait", "q_interval")) %>%
                          dplyr::mutate(sig          = pval_mixture, 
                                        significance = dplyr::case_when(permuted == "yes" ~ "permuted",
                                        sig         <= alpha_level & p_empirical <= alpha_level / n_tests ~ "sig. (Bonferroni)",
                                        sig         <= alpha_level & p_empirical <= alpha_level ~ "sig.", TRUE ~ "nonsig.")) %>%
                          left_join(intervals_df, by = "q_interval") %>% reorder_traits() %>% dplyr::filter(trait != "Plant Height") %>%
                          dplyr::mutate(esm_interval = factor(esm_interval, levels = esm_order)) 
                         
Var_part_combined_sub   = Var_part_combined %>% 
                          dplyr::filter(trait %in% traits_subset) %>% dplyr::bind_rows(dplyr::slice(., 1) %>%
                          dplyr::mutate(significance = factor("sig. (Bonferroni)", levels = levels(significance)), LLR_diff  = NA_real_))

#Function for figure    
Var_binned_plot_func  <- function(data, ncol, nrow = NULL) {
                        
                          ggplot(data, aes(x = esm_interval, y = LLR_diff)) +
                          geom_point(data = filter(data, significance == "permuted"), aes(shape = significance),
                                     color = "grey60", fill = NA, size = 1, stroke = 0.5, alpha = 0.5) +
                          geom_line(data = filter(data, permuted == "no"), aes(group = trait),
                                     color = "black", linewidth = 0.4, alpha = 0.6) +
                          geom_point(data = filter(data, significance == "nonsig."), aes(shape = significance),
                                     color = color_to_use, fill = NA, size = 1.3, stroke = 1.2) +
                          geom_point(data = filter(data, significance == "sig."), aes(shape = significance),
                                     color = color_to_use, fill = color_to_use, size = 4, stroke = 0.2) +
                          geom_point(data = filter(data, significance == "sig. (Bonferroni)"), aes(shape = significance),
                                     color = color_to_use, fill = color_to_use, size = 4, stroke = 0.2) +
                          geom_hline(yintercept = qchisq(0.95, df = 1), linetype = "dashed", color = "red", linewidth = 0.5) +
                          facet_wrap(~ trait, ncol = ncol, nrow = nrow) +
                          theme_bw() +
                          theme(legend.position      = "bottom",
                                legend.justification = "center",
                                legend.background    = element_rect(fill = alpha("white", 0.8), color = "black"),
                                legend.key           = element_rect(fill = "transparent", color = NA),
                                legend.box           = "vertical", 
                                legend.spacing.x     = unit(6, "mm"), 
                                legend.title         = element_text(size = 10, face = "bold", hjust = 0.5),
                                strip.text           = element_text(size = 10),
                                axis.text            = element_text(size = 10),
                                axis.text.x          = element_text(angle = 90, hjust = 1, vjust = 0.5)) +
                          scale_shape_manual(name = "Empirical p-value ", 
                                             values = c("permuted" = 1, "nonsig." = 21, "sig." = 21, "sig. (Bonferroni)" = 23),
                                             labels = c("Permuted", "P-value > 0.05", "P-value < 0.05", "P-value < 0.005")) +
                          scale_fill_manual(name = "Empirical p-value ", 
                                             values = c("permuted" = NA, "nonsig." = NA, "sig." = color_to_use, "sig. (Bonferroni)" = color_to_use)) +
                          scale_color_manual(name = "Empirical p-value ", 
                                             values = c("permuted" = "grey60", "nonsig." = color_to_use, "sig." = color_to_use)) +
                          guides(shape  = guide_legend(override.aes = 
                                 list(size = c(2, 2, 4, 5), fill = c(NA, NA, "grey", "sig. (Bonferroni)" = "grey"),
                                 color  = c("grey60", "grey", "grey", "grey"),
                                 stroke = c(0.5, 1.2, 0.2, 0.2))), fill = "none", color = "none", size = "none") +
                          labs(y = "Likelihood-ratio test statistic", x = "") + 
                          scale_x_discrete(na.translate = FALSE)}
                          
#Plots
Var_binned_plot        = Var_binned_plot_func(Var_part_combined, ncol = 4, nrow = 3)
Var_binned_plot_sub    = Var_binned_plot_func(Var_part_combined_sub, ncol = 3, nrow = 2)
 
#Table
Var_part_table         = Var_part_combined %>% 
                         dplyr::select(c("trait", "esm_interval", "LLR_diff", "pval_chisq", "pval_mixture", "p_empirical", "permuted")) %>%
                         dplyr::mutate(across(where(is.numeric), ~ signif(., 5)), "analysis" = "Variance partition") 
                                                  
#############################################################
#H) Variance partition (unscaled variance components)
#############################################################
                         
color_vec              = c("G" = viridis_colors[4],
                           "P" = viridis_colors[9])
                           
variance_unscaled_df   = Variance_components %>%
                         dplyr::filter(model == "M1", component != "error") %>%
                         left_join(intervals_df, by = "q_interval") %>%
                         dplyr::group_by(trait, q_interval, esm_interval) %>%
                         dplyr::mutate(proportion = sigma / sum(sigma, na.rm = TRUE)) %>%
                         dplyr::ungroup() %>%
                         reorder_traits() %>% dplyr::filter(trait != "Plant Height") %>%
                         dplyr::mutate(esm_interval = factor(esm_interval, 
                                       levels = unique(intervals_df$esm_interval[order(intervals_df$q_interval)])))

Variance_unscaled_plot = ggplot(variance_unscaled_df, aes(x = esm_interval, y = proportion, fill = component)) +
                         geom_col() +
                         scale_fill_manual(values = color_vec, breaks = c("G", "P")) +
                         facet_wrap(~ trait, ncol = 4, nrow = 3, scales = "free_y") +
                         labs(y = "Proportion of genetic variance (unscaled)", x = "", fill = "Component") +
                         theme_bw() +
                         theme(axis.text.x = element_text(angle = 90, hjust = 1),
                               legend.position = "bottom")
                                                          
#############################################################
#I) Validation (Baseline model)
#############################################################

color_to_use_v2         = c("Mean partition" = viridis_colors[3], "Variance partition" = viridis_colors[7])

sig_levels              = c("permuted", "nonsig.", "sig.", "sig. (Bonferroni)")

Baseline_clusters       = Validation %>%
                          dplyr::filter(random_model == "M0", fixed_model == "X1", permuted == "no") %>%
                          dplyr::group_by(trait, fold) %>% dplyr::summarise(accuracy = mean(accuracy), .groups = "drop") %>% 
                          reorder_traits() %>% dplyr::filter(trait != "Plant Height") 

Baseline_summary        = Baseline_clusters %>%
                          dplyr::group_by(trait) %>%
                          dplyr::summarise(baseline = mean(accuracy), se = sd(accuracy) / sqrt(dplyr::n()), .groups = "drop")

Validation_M0_plot      = ggplot(Baseline_clusters, aes(x = accuracy, y = trait)) +
                          geom_point(aes(color = factor(fold)), size = 2, position = position_jitter(height = 0.12, width = 0)) +
                          geom_errorbarh(data = Baseline_summary, aes(y = trait, xmin = baseline - se, xmax = baseline + se),
                                         height = 0.2, linewidth = 0.8, color = "black", inherit.aes = FALSE) +
                          geom_point(data = Baseline_summary, aes(x = baseline, y = trait), size = 3, color = "black", inherit.aes = FALSE) +
                          labs(x = "Prediction accuracy (correlation)", y = "", color = "") + theme_bw() +
                          geom_vline(xintercept = 0, color = "red", linetype = "dashed") +
                          scale_color_viridis_d(name = "Genetic cluster", option = "D") +
                          guides(color = guide_legend(nrow = 1)) + 
                          theme(legend.position = "bottom")

#############################################################
#J) Validation (Extended model)- within cluster
#############################################################

#Table
Validation_cluster_table= Validation %>%
                          dplyr::filter(permuted == "no") %>% 
                          dplyr::filter(!(random_model == "M0" & fixed_model == "X1")) %>%
                          dplyr::left_join(Baseline_clusters %>% dplyr::rename(baseline = accuracy), by = c("trait", "fold")) %>% 
                          dplyr::mutate(improv    = accuracy - baseline,
                                        partition = if_else(fixed_model == "X2", "Mean partition", "Variance partition")) %>% 
                          reorder_traits() %>% dplyr::filter(trait != "Plant Height") %>% 
                          left_join(intervals_df, by = "q_interval") %>% 
                          dplyr::select(c("trait", "esm_interval", "q_interval", "fold", "partition", "baseline", "improv")) 

#Prepare plot                          
Validation_within       = Validation 

Validation_within_final = Validation_within %>%
                          dplyr::left_join(Baseline_clusters %>% dplyr::rename(baseline = accuracy), by = c("trait", "fold")) %>%
                          dplyr::filter(!(random_model == "M0" & fixed_model == "X1")) %>%
                          dplyr::mutate(improv    = accuracy - baseline,
                                        partition = if_else(fixed_model == "X2", "Mean partition", "Variance partition"))

Validation_within_pempirical = Validation_within_final %>%
                               dplyr::group_by(trait, partition, q_interval, fold) %>%
                               dplyr::summarise(
                                 observed_improv = improv[permuted == "no"][1],
                                 r = if (is.na(observed_improv)) {
                                       NA_integer_
                                     } else if (observed_improv >= 0) {
                                       sum(improv[permuted == "yes"] >= observed_improv, na.rm = TRUE)
                                     } else {
                                       sum(improv[permuted == "yes"] <= observed_improv, na.rm = TRUE)
                                     },
                                 n = sum(permuted == "yes" & !is.na(improv)),
                                 p_empirical = (r + 1) / (n + 1),
                                 .groups = "drop")

Validation_within_combined = Validation_within_final %>%
                             dplyr::left_join(Validation_within_pempirical, by = c("trait", "partition", "q_interval", "fold")) %>%
                             dplyr::left_join(intervals_df, by = "q_interval") %>%
                             dplyr::mutate(significance = dplyr::case_when(permuted == "yes" ~ "permuted",
                                                                           improv > 0 & p_empirical <= alpha_level / n_tests ~ "sig. (Bonferroni)",
                                                                           improv > 0 & p_empirical <= alpha_level ~ "sig.", .default = "nonsig."),
                                           significance = factor(significance, levels = sig_levels),
                                           esm_start    = as.numeric(stringr::str_extract(esm_interval, "(?<=\\[)[^,]+")),
                                           esm_interval = forcats::fct_reorder(esm_interval, esm_start, .fun = min),
                                           group = paste0(trait, partition, fold), analysis = "Validation within") %>%
                             reorder_traits() %>% dplyr::filter(trait != "Plant Height")
                             
Validation_within_combined_sub = Validation_within_combined%>% 
                             dplyr::filter(trait %in% traits_subset) %>% dplyr::bind_rows(dplyr::slice(., 1) %>%
                             dplyr::mutate(significance = factor("sig. (Bonferroni)", levels = levels(significance)), LLR_diff  = NA_real_))
                             
# Plot function: within-cluster validation
Val_within_plot_func      = function(data_input) {
                            ggplot(data_input, aes(x = esm_interval, y = improv)) +
                            geom_line(data = dplyr::filter(data_input, permuted == "no"), aes(group = fold, color = factor(fold)),
                                      linewidth = 0.5, alpha = 0.8) +
                            geom_point(data = dplyr::filter(data_input, significance %in% c("sig.", "sig. (Bonferroni)")),
                                       aes(shape = significance, color = factor(fold), fill = factor(fold), size = significance), stroke = 0.2) +
                            geom_hline(yintercept = 0, linetype = "dashed", color = "red", linewidth = 0.5) +
                            facet_grid(partition ~ trait) +
                            theme_bw() +
                            scale_color_viridis_d(name = "Genetic cluster", option = "D") +
                            scale_fill_viridis_d(name = "Genetic cluster", option = "D", guide = "none") +
                            scale_shape_manual(name = "Empirical p-value", values = c( "sig." = 21, "sig. (Bonferroni)" = 23),
                                               labels = c("sig.", "sig. (Bonferroni)"),
                                               breaks = c("sig.", "sig. (Bonferroni)"),
                            guide = guide_legend(order = 2, override.aes = list(size = c(4, 4), fill = c("grey30", "grey30"),
                                                 color = c("grey30", "grey30"), stroke = c(0.2, 0.2)))) +
                            scale_size_manual(values = c("sig." = 2, "sig. (Bonferroni)" = 3), guide = "none") +
                            scale_x_discrete(drop = TRUE, na.translate = FALSE) +
                            coord_cartesian(ylim = c(-0.5, 0.5)) +
                            labs(y = "Improvement in prediction accuracy", x = "") +
                            guides(color = guide_legend(order = 1, nrow = 1, byrow = TRUE)) +
                            theme(legend.position  = "bottom",
                                  legend.direction = "horizontal",
                                  legend.box       = "vertical",
                                  legend.justification = "center",
                                  legend.box.spacing   = unit(0.1, "cm"),
                                  legend.spacing.y     = unit(0.05, "cm"),
                                  legend.key.size      = unit(0.6, "lines"),
                                  legend.text          = element_text(size = 10),
                                  legend.title         = element_text(size = 10),
                                  legend.margin        = margin(0, 0, 0, 0),
                                  strip.text           = element_text(size = 9),
                                  axis.text            = element_text(size = 9),
                                  axis.text.x          = element_text(angle = 90, hjust = 1, vjust = 0.5)) }

Val_within_plot     = Val_within_plot_func(Validation_within_combined)
Val_within_plot_sub = Val_within_plot_func(Validation_within_combined_sub)

#############################################################
#K) Validation (Extended model)- across cluster
#############################################################

Validation_CI           = Validation_cluster_table %>%
                          dplyr::group_by(trait, esm_interval, partition) %>%
                          dplyr::summarise(n           = sum(!is.na(improv)), 
                                           mean_improv = mean(improv, na.rm = TRUE),
                                           se          = sd(improv, na.rm = TRUE) / sqrt(n),
                                           CI_lower    = mean_improv - stats::qt(0.975, df = n - 1) * se,
                                           CI_upper    = mean_improv + stats::qt(0.975, df = n - 1) * se, .groups = "drop")

Validation_across       = Validation %>%
                          dplyr::group_by(trait, random_model, fixed_model, permutation, permuted, q_interval) %>%
                          dplyr::summarise(mean_accuracy = mean(accuracy, na.rm = TRUE),
                                           se_accuracy   = sd(accuracy, na.rm = TRUE) / sqrt(dplyr::n()), .groups = "drop")

M0_PA                   = Validation_across %>%
                          dplyr::filter(random_model == "M0", fixed_model == "X1", permuted == "no") %>%
                          dplyr::select(trait, baseline = mean_accuracy, `baseline (se)` = se_accuracy)

Validation_final        = Validation_across %>%
                          dplyr::left_join(M0_PA, by = "trait") %>%
                          dplyr::filter(!(random_model == "M0" & fixed_model == "X1")) %>%
                          dplyr::mutate(improv    = mean_accuracy - baseline,
                                        partition = if_else(fixed_model == "X2", "Mean partition", "Variance partition"))

Validation_pempirical   = Validation_final %>%
                          dplyr::group_by(trait, partition, q_interval) %>%
                          dplyr::summarise(observed_improv = improv[permuted == "no"][1],
                                           r               = if (observed_improv >= 0) { sum(improv[permuted == "yes"] >= observed_improv)
                                                                                } else { sum(improv[permuted == "yes"] <= observed_improv)},
                                           n               = sum(permuted == "yes"),
                                           p_empirical     = (r + 1) / (n + 1), .groups = "drop")

Validation_combined     = Validation_final %>%
                          dplyr::left_join(intervals_df, by = "q_interval") %>%
                          dplyr::left_join(Validation_pempirical, by = c("trait", "partition", "q_interval")) %>%
                          dplyr::mutate(significance = dplyr::case_when(permuted == "yes"                                   ~ "permuted",
                                                                        improv > 0 & p_empirical <= alpha_level / n_tests   ~ "sig. (Bonferroni)",
                                                                        improv > 0 & p_empirical <= alpha_level             ~ "sig.",
                                                                        .default                                            = "nonsig."),
                                        significance = factor(significance, levels = sig_levels),
                                        point_size   = if_else(permuted == "yes", 0.5, 5),
                                        esm_start    = as.numeric(stringr::str_extract(esm_interval, "(?<=\\[)[^,]+")),
                                        esm_interval = forcats::fct_reorder(esm_interval, esm_start, .fun = min),
                                        group        = paste0(trait, partition),
                                        analysis     = "Validation") %>% reorder_traits() %>% dplyr::filter(trait != "Plant Height") %>%
                          dplyr::bind_rows(tibble::tibble(significance = factor(setdiff(sig_levels, 
                                                                                unique(as.character(.$significance))), levels = sig_levels))) %>%
                          dplyr::left_join(Validation_CI %>% dplyr::select(trait, esm_interval, partition, CI_lower, CI_upper),
                                           by = c("trait", "esm_interval", "partition"))

Validation_combined_sub = Validation_combined %>% 
                          dplyr::filter(trait %in% traits_subset) %>% dplyr::bind_rows(dplyr::slice(., 1))

#Function
Val_binned_plot_func    <- function(data_input, ncol, nrow = NULL) {
                                                                                                                             
                           ggplot(data_input, aes(x = esm_interval, y = improv)) +
                           geom_line(data = filter(data_input, permuted == "no"), aes(group = partition, color = partition),
                                     linewidth = 0.5, alpha = 0.8) +
                           geom_point(data = filter(data_input, significance == "nonsig."), 
                                  aes(shape = significance, color = partition), fill = NA, size = 1.5, stroke = 1.2) +
                           geom_point(data = filter(data_input, significance %in% c("sig.", "sig. (Bonferroni)")),
                           aes(shape = significance, color = partition, fill = partition, size = significance), stroke = 0.2) +
                           geom_hline(yintercept = 0, linetype = "dashed", color = "red", linewidth = 0.5) +
                           geom_errorbar(data = dplyr::filter(data_input, permuted == "no"),
                                                aes(ymin = CI_lower, ymax = CI_upper, color = partition), width = 0.15, linewidth = 0.4) +
                           facet_wrap(~ trait, ncol = ncol, nrow = nrow) +
                           theme_bw() +
                           theme(legend.position      = "bottom",
                                 legend.title         = element_text(size = 10, face = "bold", hjust = 0.5),
                                 legend.direction     = "horizontal",
                                 legend.box           = "vertical",
                                 legend.background    = element_blank(),
                                 legend.justification = "center",
                                 plot.title           = element_text(size = 12, hjust = 0.5),
                                 strip.text           = element_text(size = 10),
                                 axis.text            = element_text(size = 10),
                                 axis.text.x          = element_text(angle = 90, hjust = 1, vjust = 0.5),
                                 axis.text.y          = element_text(angle = 90, hjust = 0.5)) +
                          scale_color_manual(name = "Partition", values = color_to_use_v2, guide = guide_legend(order = 1),  na.translate = FALSE) +
                          scale_fill_manual(name = "Partition",  values = color_to_use_v2, guide = guide_legend(order = 1),  na.translate = FALSE) +
                          scale_shape_manual(name = "Empirical p-value  ",
                                             values = c("nonsig." = 21, "sig." = 21, "sig. (Bonferroni)" = 23),
                                             labels = c("P-value > 0.05", "P-value < 0.05", "P-value < 0.005"),
                          guide = guide_legend(order = 2, override.aes = list(size  = c(3, 4, 4), 
                          fill  = c(NA, "#4D4D4D", "#4D4D4D"),
                          color = c("#1A1A1A", "#4D4D4D", "#4D4D4D"), stroke = c(2, 0.2, 0.2)))) +
                          scale_size_manual(values = c("permuted" = 1, "nonsig." = 1.5, "sig." = 4, "sig. (Bonferroni)" = 4), guide = "none") +
                          labs(y = "Improvement in prediction accuracy", x = "") + scale_x_discrete(drop = TRUE) + ylim(-0.2, 0.2) +
                          theme(legend.key.size   = unit(2, "lines"),  
                                legend.text       = element_text(size = 10),
                                legend.title      = element_text(size = 10), 
                                legend.spacing.y  = unit(0.2, "cm"),     
                                legend.margin     = margin(0, 0, 0, 0),  
                                legend.box.margin = margin(-5, 0, 0, 0)) }
                                                               
#Plots
Val_binned_plot        = Val_binned_plot_func(Validation_combined, ncol = 4, nrow = 3)
Val_binned_plot_sub    = Val_binned_plot_func(Validation_combined_sub, ncol = 3, nrow = 2)
                                                                            
#############################################################
#L) LDdecay analysis
#############################################################

esm_order              = c("Neutral", "[-12.8, -5.5)", "[-5.5, -4.5)", "[-4.5, -3.9)", "[-3.9, -3.3)", "[-3.3, -2.8)",
                                      "[-2.8, -2.1)",  "[-2.1, -1)", "[-1, 1.1)", "[1.1, 3)", "[3, 9.2)", "[3, 9.2]")

target_snps            = SNPs_freq %>% dplyr::filter(pmin(ALT_freq, 1 - ALT_freq) >= 0.05) %>% pull(CHROM_POS)

LDdecay_ext_final      = LDdecay_ext %>%
                         dplyr::filter(CHROM_POS %in% target_snps) %>%
                         dplyr::select(CHROM_POS, D, r, r2, esm_score_DA, esm_interval_DA) %>%
                         dplyr::mutate(esm_interval_DA = as.character(esm_interval_DA),
                                       esm_interval_DA = tidyr::replace_na(esm_interval_DA, "Neutral"),
                                       esm_interval_DA = factor(esm_interval_DA, levels = esm_order)) 
                                          
#Determine best model
LDdecay_model_log       = glm(r2 ~ D + D:esm_interval_DA, data = LDdecay_ext_final, family = Gamma(link = "log"))
LDdecay_model_inverse   = glm(r2 ~ D + D:esm_interval_DA, data = LDdecay_ext_final, family = Gamma(link = "inverse"))
AIC(LDdecay_model_log, LDdecay_model_inverse)

#Determine if interaction-term is significant
LDdecay_model_inverse_A = glm(r2 ~ D, data = LDdecay_ext_final, family = Gamma(link = "inverse"))
LDdecay_model_inverse_B = glm(r2 ~ D + esm_interval_DA, data = LDdecay_ext_final, family = Gamma(link = "inverse"))
LDdecay_model_inverse_C = glm(r2 ~ D + esm_interval_DA + D:esm_interval_DA, data = LDdecay_ext_final, family = Gamma(link = "inverse"))

intercept_table         = anova(LDdecay_model_inverse_A, LDdecay_model_inverse_B, test="Chisq") %>% as.data.frame() %>%
                          dplyr::mutate("analysis" = "LD-intercept") 

slope_table             = anova(LDdecay_model_inverse_B, LDdecay_model_inverse_C, test="Chisq") %>% as.data.frame() %>%
                          dplyr::mutate("analysis" = "slopes") 
                          
LDdecay_test_results    = dplyr::bind_rows(intercept_table %>% dplyr::filter(!is.na(Df)),
                                           slope_table %>% dplyr::filter(!is.na(Df))) %>%
                          dplyr::transmute(analysis, df = Df, LR = Deviance, 
                                           p_value = `Pr(>Chi)`, p_value_formatted = format.pval(`Pr(>Chi)`, digits = 3))

#############################################################
                          
current_model           = LDdecay_model_inverse_C

fill_colors             = c("[-12.8, -5.5)" = "#440154",  "[-5.5, -4.5)"  = "#482878", "[-4.5, -3.9)"  = "#3E4989",
                            "[-3.9, -3.3)"  = "#31688E",  "[-3.3, -2.8)"  = "#26828E", "[-2.8, -2.1)"  = "#1F9E89",
                            "[-2.1, -1)"    = "#35B779",  "[-1, 1.1)"     = "#6DCD59", "[1.1, 3)"      = "#B4DE2C",
                            "[3, 9.2]"      = "#FDE725",  "[3, 9.2)"      = "#FDE725", "[-12.8, 9.2]"  = "grey", "Neutral" = "black")

pred_data               = LDdecay_ext_final %>%
                          dplyr::distinct(esm_interval_DA) %>%
                          tidyr::expand_grid(D = seq(0, max(LDdecay_ext_final$D, na.rm = TRUE), length.out = 500)) %>%
                          dplyr::mutate(r2_pred = predict(current_model, newdata = ., type = "response")) %>%
                          dplyr::arrange(esm_interval_DA, D)

linetype_vals           = setNames(ifelse(levels(factor(pred_data$esm_interval_DA)) == "4-fold degenerate", "dashed", "solid"),
                          levels(factor(pred_data$esm_interval_DA)))

LD_decay_plot           = ggplot(LDdecay_ext_final, aes(x = D, y = r2, color = esm_interval_DA)) +
                          geom_point(alpha = 0) +
                          geom_line(data = pred_data, aes(y = r2_pred, linetype = esm_interval_DA), linewidth = 0.75) +
                          geom_hline(yintercept = 0.2, color = "red", linetype = "dashed") +
                          scale_color_manual(values = fill_colors) +
                          scale_linetype_manual(values = linetype_vals) +
                          labs(x = "Distance (bp)", y = expression(LD~(r^2)), color = "interval") +
                          theme_bw() +
                          theme(legend.position = "left") +
                          coord_cartesian(xlim = c(0, 50000), ylim = c(0, 0.4)) +
                          guides(color = guide_legend(nrow = 10), linetype = "none")

LD_decay_plot_upd       = LD_decay_plot + theme(legend.position = "none")

#############################################################
#M) SFS analysis: Prepare model outputs
#############################################################

bin_order               = c("[-12.8, -5.5)", "[-5.5, -4.5)", "[-4.5, -3.9)", "[-3.9, -3.3)", "[-3.3, -2.8)", "[-2.8, -2.1)", 
                            "[-2.1, -1)", "[-1, 1.1)", "[1.1, 3)", "[3, 9.2)", "[3, 9.2]", "[-12.8, 9.2]")
                            
SFS                     = SFS_DFE_marginal[["SFS_spectra"]] %>%
                          pivot_longer(cols = c(predicted_sel, observed_neu, observed_sel), names_to = "Spectra", values_to = "Count") %>%
                          group_by(esm_interval, Spectra) %>%
                          dplyr::mutate(Proportion = Count / sum(Count), interval = bin) %>% ungroup() %>% 
                          dplyr::mutate(esm_interval = factor(esm_interval, levels = bin_order)) %>% 
                          dplyr::filter(bin %in% 1:10) #subsampled to 10
                          
SFS_sel                 = SFS %>% dplyr::filter(Spectra == "predicted_sel")
                                                  
DFE_discrete            = SFS_DFE_marginal[["DFE_dis"]] %>% dplyr::mutate(esm_interval = factor(esm_interval, levels = bin_order))

SFS_param               = SFS_DFE_marginal[["SFS_param"]] %>% dplyr::mutate(esm_interval = factor(esm_interval, levels = bin_order))
                                                      
#############################################################
#N) SFS analysis: Checks
############################################################# 

SFS_upd                 = SFS %>% 
                          dplyr::filter(esm_interval != "[-12.8, 9.2]") %>% 
                          dplyr::mutate(Spectra = recode_factor(Spectra, observed_neu = "SFS (neutral)", predicted_sel = "SFS (Selected)")) %>% 
                          dplyr::filter(Spectra != "observed_sel") 
                       
SFS_prop_plot           = ggplot(SFS_upd, aes(x = interval, y = Proportion, fill = Spectra)) +
                          geom_bar(stat = "identity", position = "dodge")  + 
                          scale_fill_viridis_d() + theme_bw() + 
                          facet_wrap(~ esm_interval, ncol = 5, nrow= 2) + 
                          theme(legend.position = "bottom",
                                axis.text.x     = element_blank()) +
                          labs(x = "Allele frequency", y = "Proportion", fill = "Spectra") + ylim(0,1)
                          
SFS_count_plot          = ggplot(SFS_upd, aes(x = interval, y = Count, fill = Spectra)) +
                          geom_bar(stat = "identity", position = "dodge")  + scale_fill_viridis_d() + theme_bw() + 
                          facet_wrap(~ esm_interval, ncol = 5, nrow= 2) + 
                          theme(legend.position = "bottom",
                                axis.text.x     = element_blank()) +
                          labs(x = "Allele frequency", y = "count", fill = "Spectra")
                                               
#############################################################
#O) SFS analysis: DFE (main text)
#############################################################

fill_colors             = c("[-12.8, -5.5)" = "#440154", "[-5.5, -4.5)" = "#482878", "[-4.5, -3.9)" = "#3E4989", "[-3.9, -3.3)" = "#31688E",
                            "[-3.3, -2.8)"  = "#26828E", "[-2.8, -2.1)" = "#1F9E89", "[-2.1, -1)"   = "#35B779", "[-1, 1.1)"    = "#6DCD59",
                            "[1.1, 3)"      = "#B4DE2C", "[3, 9.2]"     = "#FDE725", "[3, 9.2)"     = "#FDE725", "[-12.8, 9.2]" = "grey")
                          
#Linear regression on P_b                          
SFS_reg                 = SFS_param %>%
                          dplyr::filter(esm_interval != "[-12.8, 9.2]") %>%
                          dplyr::mutate(lower    = as.numeric(str_match(esm_interval, "^[\\[(]\\s*(-?[0-9.]+)\\s*,")[, 2]),
                                        upper    = as.numeric(str_match(esm_interval, ",\\s*(-?[0-9.]+)\\s*[\\])]$")[, 2]),
                                        midpoint = (lower + upper) / 2)

fit                     = lm(p_b ~ midpoint, data = SFS_reg)
summary(fit)
confint(fit)
cor.test(SFS_reg$midpoint, SFS_reg$p_b, method = "spearman")

#Correlations
pear  = cor.test(SFS_reg$midpoint, SFS_reg$p_b, method = "pearson")
spear = cor.test(SFS_reg$midpoint, SFS_reg$p_b, method = "spearman", exact = FALSE)

fmt_p = function(p) ifelse(p < 0.001, "< 0.001", sprintf("= %.3f", p))
label = sprintf("Pearson r = %.2f, P %s\nSpearman \u03c1 = %.2f, P %s", pear$estimate,  fmt_p(pear$p.value), spear$estimate, fmt_p(spear$p.value))

# Plot
rank_plot               = ggplot(SFS_reg, aes(x = midpoint, y = p_b)) +
                          geom_hline(yintercept = 0, colour = "grey85", linewidth = 0.4) +
                          geom_smooth(method = "lm", formula = y ~ x, se = TRUE, colour = "black", fill = "grey70", alpha = 0.3, linewidth = 0.9) +
                          geom_point(shape = 21, fill = "black", colour = "white", size = 4.5, stroke = 0.9) +
                          annotate("text", x = -Inf, y = Inf, label = label, hjust = -0.04, vjust = 1.25, size = 3.5, lineheight = 1.15) +
                          scale_x_continuous(breaks = pretty_breaks(7)) +
                          scale_y_continuous(labels = label_percent(accuracy = 1), expand = expansion(mult = c(0.03, 0.08))) +
                          labs(x = "Evolutionary score midpoint", 
                               y = expression(atop("Proportion of", atop("beneficial mutations", "(" * p[b] * ")")))) +
                          theme_classic(base_size = 13) +
                          theme(axis.text  = element_text(colour = "black"),
                                axis.title = element_text(colour = "black"),
                                axis.line  = element_line(colour = "black", linewidth = 0.5),
                                axis.ticks = element_line(colour = "black"))
                                  
#DFE discrete
DFE_discrete            = SFS_DFE_marginal[["DFE_dis"]] %>% dplyr::mutate(esm_interval = factor(esm_interval, levels = bin_order))

DFE_discrete_plot       = ggplot(DFE_discrete, 
                          aes(x = interval, y = proportion, fill = esm_interval)) +
                          geom_bar(stat = "identity", position = "dodge") + 
                          geom_errorbar(aes(ymin = proportion - LC, ymax = proportion + UC), width = 0.2, position = position_dodge(0.9)) + 
                          scale_fill_manual(values = fill_colors) + 
                          theme_bw() + 
                          theme(legend.position = "bottom", legend.title = element_text(hjust = 0.5)) +
                          guides(fill = guide_legend(title.position = "top", nrow = 1)) +
                          labs(x = "Scaled selection coefficients", y = "DFE", fill = "Evolutionary score (interval)")
                          
DFE_discrete_plot_final = cowplot::ggdraw(DFE_discrete_plot) + cowplot::draw_plot(rank_plot, x = 0.58, y = 0.55, width = 0.38, height = 0.38)
                          
#Histogram                           
DA_quantiles          = quantile(SNPs_missense$esm_score_DA, probs = seq(0, 1, by = 0.1)) %>% unname()
label_DA_df           = data.frame(x = DA_quantiles, y = 700 * 1.05, label = round(DA_quantiles, 1))

Histogram_DA_plot       = ggplot(SNPs_missense, aes(x = esm_score_DA, fill = esm_interval_DA)) + 
                          geom_histogram(alpha = 1, bins = 150) +
                          geom_vline(xintercept = DA_quantiles, linetype = "dashed", color = "black") + 
                          scale_fill_manual(values = fill_colors) + 
                          geom_text(data = label_DA_df, aes(x = x, y = y, label = label), angle = 90, vjust = -0.5, size = 4, inherit.aes = FALSE) +
                          labs(x = "Evolutionary scores of derived alleles", y = "") +
                          theme_bw() + theme(legend.position = "none") + ylim(0, 800)

#Combine plots                                                                             
Final_DFE_plot_ext      = ggpubr::ggarrange(Histogram_DA_plot, LD_decay_plot_upd, DFE_discrete_plot_final, nrow = 3, ncol = 1, 
                          labels = c("A", "B", "C"), heights = c(2, 2, 2.75))
                                                                           
#############################################################
#P) SFS analysis: SFS + DFE (supplementary)
#############################################################

SFS_DFE                  = list()

for(current_range in bin_order) {
print(current_range)

current_SFS              = SFS_sel %>% dplyr::filter(esm_interval == current_range)

SFS_plot                 = ggplot(current_SFS, aes(x = interval, y = Proportion, fill = esm_interval)) +
                           geom_bar(stat = "identity", alpha = 0.75) +  
                           theme_bw() + 
                           theme(legend.position = "none",
                                 axis.text.x     = element_blank(),
                                 axis.title.y    = element_text(size = 10)) +
                           scale_fill_manual(values = fill_colors) +
                           labs(x = "Allele frequency", y = bquote(P[S] * ", " * .(current_range))) + ylim(0, 1) +
                           theme(legend.position = "none")
                                               
current_DFE              = DFE_discrete %>% dplyr::filter(esm_interval == current_range)
                           
DFE_plot                 = ggplot(current_DFE, aes(x = interval, y = proportion, fill = esm_interval)) +
                           geom_bar(stat = "identity", position = "dodge") + 
                           geom_errorbar(aes(ymin = proportion - LC, ymax = proportion + UC), width = 0.2, position = position_dodge(0.9)) +
                           theme_bw() +
                           theme(legend.position = "none",
                                 axis.text.x     = element_text(angle = 25, hjust = 1, size = 6),
                                 axis.text.y     = element_text(size = 6),                    
                                 axis.title.x    = element_text(size = 7),                          
                                 axis.title.y    = element_text(size = 7),  
                                 plot.background = element_blank()) + 
                           scale_fill_manual(values = fill_colors) +
                           labs(x = "Scaled selection coefficients", y = "DFE") + ylim(0,1) +
                           theme(legend.position = "none")

DFE_plot                 = DFE_plot +  labs(x = "", y = "DFE")
                                                    
SFS_DFE[[current_range]] = SFS_plot + inset_element(DFE_plot, left = 0.10, bottom = 0.25, right = 0.80, top = 0.99)  }


SFS_unbinned_plot        = ggpubr::ggarrange(SFS_DFE[["[-12.8, 9.2]"]], labels = c("A"), nrow = 1, ncol = 1)  

SFS_binned_plots         = ggpubr::ggarrange(SFS_DFE[["[-12.8, -5.5)"]],SFS_DFE[["[-5.5, -4.5)"]],
                                             SFS_DFE[["[-4.5, -3.9)"]], SFS_DFE[[ "[-3.9, -3.3)"]],
                                             SFS_DFE[["[-3.3, -2.8)"]], SFS_DFE[["[-2.8, -2.1)"]],
                                             SFS_DFE[["[-2.1, -1)"]],   SFS_DFE[[ "[-1, 1.1)"]],
                                             SFS_DFE[["[1.1, 3)"]],     SFS_DFE[["[3, 9.2)"]],
                          labels =c("B","C","D", "E", "F", "G", "H", "I", "J", "K"), nrow = 5, ncol = 2, common.legend = F)   
                          
SFS_combined_plots       = ggpubr::ggarrange(SFS_unbinned_plot, SFS_binned_plots, nrow = 2, ncol = 1, labels = c("A", "B"), heights = c(2.5, 12)) 

#############################################################
#Q) SFS analysis: DFE (reviewer)
#############################################################

fill_colors_ext          = c("[0, 0.1)"   = "#440154", "[0.1, 0.2)" = "#482878", "[0.2, 0.3)" = "#3E4989", "[0.3, 0.4)" = "#31688E",
                             "[0.4, 0.5)" = "#26828E", "[0.5, 0.6)" = "#1F9E89", "[0.6, 0.7)" = "#35B779", "[0.7, 0.8)" = "#6DCD59",
                             "[0.8, 0.9)" = "#B4DE2C", "[0.9, 1]"   = "#FDE725")


SFS_DFE_marginal_ext     = SFS_DFE_marginal_ext %>% dplyr::filter(!grepl("^\\[.*\\]$", esm_interval))

SFS_DFE_marginal_ext_final = SFS_DFE_marginal_ext %>%
                             dplyr::mutate(lower = as.numeric(stringr::str_match(esm_interval, "^\\[(-?[0-9.]+),")[, 2])) %>%
                             dplyr::group_by(outgroup, filtering) %>%
                             dplyr::mutate(q_rank = dplyr::dense_rank(lower),
                                           q_interval = factor(
                                             dplyr::case_when(
                                               q_rank == 1  ~ "[0, 0.1)",
                                               q_rank == 2  ~ "[0.1, 0.2)",
                                               q_rank == 3  ~ "[0.2, 0.3)",
                                               q_rank == 4  ~ "[0.3, 0.4)",
                                               q_rank == 5  ~ "[0.4, 0.5)",
                                               q_rank == 6  ~ "[0.5, 0.6)",
                                               q_rank == 7  ~ "[0.6, 0.7)",
                                               q_rank == 8  ~ "[0.7, 0.8)",
                                               q_rank == 9  ~ "[0.8, 0.9)",
                                               q_rank == 10 ~ "[0.9, 1]"),levels = names(fill_colors_ext))) %>% dplyr::ungroup()

DFE_discrete_plot_ext    = ggplot(SFS_DFE_marginal_ext_final,aes(x = interval, y = proportion, fill = q_interval)) +
                           geom_bar(stat = "identity", position = position_dodge(0.9)) +
                           geom_errorbar(aes(ymin = proportion - LC, ymax = proportion + UC), width = 0.2, position = position_dodge(0.9)) +
                           scale_fill_manual(values = fill_colors_ext, drop = FALSE) +
                           facet_grid(outgroup ~ filtering) +
                           theme_bw() +
                           theme(legend.position = "bottom",
                                 legend.title = element_text(hjust = 0.5)) +
                           guides(fill = guide_legend(title.position = "top", nrow = 1)) +
                           labs(x = "Scaled selection coefficients", y = "DFE", fill = "Quantile interval")

#############################################################
#R) Allele frequency plot
#############################################################
                                                                                                                                            
input_data               = esm_scores %>% 
                           dplyr::mutate(identifier = paste(CHROM_POS, TRANSCRIPT_ID, sep = "_")) %>% 
                           dplyr::filter(!is.na(esm_score) & !is.na(sift_score) & !is.na(SAP_frequency)) %>%
                           dplyr::mutate(esm_score_scaled  = (esm_score  - min(esm_score)) / (max(esm_score)   - min(esm_score)),
                                         sift_score_scaled = (sift_score - min(sift_score)) / (max(sift_score) - min(sift_score))) %>% 
                           dplyr::select(-c("esm_score", "sift_score")) %>% 
                           pivot_longer(cols = c(esm_score_scaled, sift_score_scaled), names_to = "evolutionary_score", values_to = "score") %>%
                           dplyr::mutate(evolutionary_score = recode(evolutionary_score, 
                           "esm_score_scaled" = "ESM", "sift_score_scaled" = "SIFT")) %>%
                           dplyr::select(c("evolutionary_score", "score", "SAP_frequency", "CHROM"))
                           
output                   = data.frame()
coef_df                  = data.frame()
 
   for(metric in unique(input_data$evolutionary_score)) {

input                    = input_data %>% dplyr::filter(evolutionary_score == metric, !is.na(score))

fit                      = gam(SAP_frequency ~ CHROM - 1 + s(score, bs="cr"), data = input)

temp_coef_df             = summary(fit) 
 
temp_coef                = data.frame("R2_adj" = temp_coef_df$r.sq, "Deviance" = temp_coef_df$dev.expl, "chi_sq" = temp_coef_df$chi.sq) %>% 
                           dplyr::mutate("evolutionary_score" = metric) %>% 
                           dplyr::mutate_if(is.numeric, round, digits = 3) 
                        
coef_df                  = rbind(temp_coef, coef_df)
  
fit_coef                 = summary(fit)$p.coeff
fit_se                   = summary(fit)$se
  
temp_output              = predict_gam(fit, values=list(x=seq(min(input$score, na.rm=TRUE), max(input$score, na.rm=TRUE), 0.001), CHROM="1")) %>%
                           dplyr::select(score, fit, se.fit) %>% as.data.frame() %>% 
                           dplyr::mutate("evolutionary_score" = metric) 
                                                
output                   = rbind(output, temp_output) }

#############################################################
#S) GAM plot
#############################################################
  
R2_sift                  = coef_df %>% dplyr::filter(evolutionary_score == "SIFT") %>% pull(R2_adj)     
R2_esm                   = coef_df %>% dplyr::filter(evolutionary_score == "ESM") %>% pull(R2_adj) 
             
GAM_v1                   = ggplot(output, 
                           aes(x = score, y = fit, color = evolutionary_score, fill = evolutionary_score)) +
                           geom_smooth_ci(evolutionary_score, size=1, linetype="solid", ci_z = qnorm(0.975), ci_alpha = 0.2) +
                           theme_bw() +
                           labs(x="Evolutionary scores of ALT alleles", y= "Allele frequency in diversity panel", color= "score", fill= "score") +
                           theme(legend.position   = "left",
                                 legend.key.size   = unit(0.75, "cm"),
                                 legend.background = element_rect(fill = "white", color = "white"),
                                 legend.key        = element_rect(fill = "white")) +
                           geom_text(aes(x = 0.65, y = 0.95, label = paste0("ESM: R2.adj = ", R2_esm,
                                                                           "\nSIFT: R2.adj = ", R2_sift)), inherit.aes = FALSE, hjust = 0, size = 3) +
                           scale_fill_viridis_d(option = "D", guide = "none") +  
                           scale_color_viridis_d(option = "D") + ylim(0,1)                                                         

allele_freq_hist_v1      = ggplot(input_data %>% dplyr::filter(evolutionary_score == "ESM"), 
                           aes(x = SAP_frequency, fill = evolutionary_score, color = evolutionary_score)) +
                           geom_histogram(bins = 50, alpha = 0.8, position = "identity") +
                           geom_density(alpha = 0.25, color = NA) +
                           scale_fill_manual(values  = "grey", name = "Score") +
                           scale_color_manual(values = "grey", name = "Score") +
                           theme_bw() +
                           labs(x = "", y = "", fill = "Score") + 
                           coord_flip() + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank()) +
                           coord_flip(expand = FALSE) +
                           theme(legend.position = "none",
                                 plot.margin = margin(0,0,0,0),
                                 axis.title  = element_blank(),
                                 axis.text.y = element_blank(),
                                 axis.ticks.y = element_blank()) + labs(x = "Distribution allele frequency") 

esm_freq_hist_v1         = ggplot(input_data, 
                           aes(x = score, fill = evolutionary_score, color = evolutionary_score)) +
                           geom_histogram(bins = 50, alpha = 0.8, position = "identity") +
                           facet_grid(~ evolutionary_score) +
                           scale_fill_viridis_d(option = "D", name = "Score") +
                           scale_color_viridis_d(option = "D", name = "Score") +
                           theme_bw() +
                           labs(x = NULL, y = "Distribution of evolutionary scores") +
                           theme(legend.position   = "none", 
                                 axis.text.y       = element_blank(),
                                 axis.ticks.y      = element_blank(),
                                 plot.margin       = margin(0, 0, 0, 0),
                                 axis.text.x       = element_blank(),
                                 axis.ticks.x      = element_blank(),
                                 axis.title        = element_blank())

main_v1                  = GAM_v1 + theme(plot.margin = margin(0, 120, 0, 0))

combined_v1              = esm_freq_hist_v1 / main_v1 + plot_layout(heights = c(1.5, 5))

combined_v1_plot         = combined_v1 + inset_element(allele_freq_hist_v1, left = 1.01, right = 1.30, bottom = -0.01, top = 1, clip = FALSE)

###############################################################################################################################
#T) Allele frequency and singleton analysis
###############################################################################################################################

Geno                     = readRDS(paste0(path, "input/model_inputs/Geno_list.rds"))[["Geno"]]

target_snps              = SNPs_missense %>% dplyr::filter(AA_info >= 0.8, Degeneracy %in% c("0"), !is.na(esm_score))

Geno_subset              = Geno[, target_snps$CHROM_POS]

DAC                      = purrr::map_dfr(colnames(Geno_subset), function(snp) {

snp_info                 = SNPs_missense %>% dplyr::filter(CHROM_POS == snp) %>% dplyr::slice(1)

alt_count                = sum(Geno_subset[, snp], na.rm = TRUE)
n_alleles                = 2 * sum(!is.na(Geno_subset[, snp]))

derived_count            = dplyr::case_when(snp_info$AA == snp_info$ALT ~ n_alleles - alt_count, 
                                            snp_info$AA == snp_info$REF ~ alt_count, TRUE ~ NA_real_)

tibble::tibble(CHROM_POS = snp, DAC = derived_count) }) %>%
                           dplyr::left_join(SNPs_missense %>%dplyr::select(CHROM_POS, AA, AA_info, REF, ALT, esm_interval_DA) %>%
                           dplyr::distinct(CHROM_POS, .keep_all = TRUE), by = "CHROM_POS")

DAC_summary              = DAC %>%
                           dplyr::group_by(esm_interval_DA) %>%
                           dplyr::summarise(n_singletons   = sum(DAC == 1, na.rm = TRUE),
                                            n_doubletons   = sum(DAC == 2, na.rm = TRUE),
                                            n_segregating  = sum(DAC > 0, na.rm = TRUE),
                                            n_unclassified = sum(is.na(DAC)), .groups = "drop") %>%
                            dplyr::mutate(prop_singletons = 100 * n_singletons / n_segregating,
                                          prop_doubletons = 100 * n_doubletons / n_segregating)

DAC_summary


DAC_plot                 = DAC %>%
                           dplyr::filter(!is.na(DAC), DAC > 0) %>%
                           dplyr::mutate(variant_class = dplyr::case_when(DAC == 1 ~ "Singleton", DAC == 2 ~ "Doubleton", TRUE ~ "Other")) %>%
                           dplyr::count(esm_interval_DA, variant_class, name = "n") %>%
                           tidyr::complete(esm_interval_DA, variant_class = c("Other", "Doubleton", "Singleton"), fill = list(n = 0)) %>%
                           dplyr::group_by(esm_interval_DA) %>%
                           dplyr::mutate(prop = 100 * n / sum(n)) %>%
                           dplyr::ungroup() %>%
                           dplyr::mutate(variant_class   = factor(variant_class, levels = c("Other", "Doubleton", "Singleton")),
                                         esm_interval_DA = factor(esm_interval_DA, levels = levels(SNPs_missense$esm_interval_DA)))

DAC_plot_figure          = ggplot(DAC_plot, aes(x = esm_interval_DA, y = prop, fill = variant_class)) +
                           geom_col(width = 0.8) +
                           scale_fill_viridis_d(name = "Derived allele count", option = "D", direction = -1) +
                           scale_x_discrete(drop = FALSE) +
                           labs(x = "Evolutionary score interval", y = "Proportion of segregating SNPs (%)") +
                           theme_bw() +
                           theme(legend.position      = c(0.98, 0.98),
                                 legend.justification = c(1, 1),
                                 legend.title         = element_text(size = 10, margin = margin(r = 10)),
                                 legend.background    = element_rect(fill = "white", colour = "black"),
                                 legend.text     = ggplot2::element_text(size = 10),
                                 axis.text       = ggplot2::element_text(size = 10),
                                 axis.text.x     = ggplot2::element_text(angle = 45, hjust = 1),
                                 legend.key.size = grid::unit(0.7, "lines"))
#Discordance analysis
outgroups_upd             = outgroups %>% dplyr::filter(CHROM_POS %in% SNPs_used$CHROM_POS) %>%
                            left_join(SNPs_missense[, c("CHROM_POS", "esm_interval_DA", "esm_score_DA", "Degeneracy")], by = "CHROM_POS") %>%
                            dplyr::filter(Degeneracy != "4")

discordance_ESM           = outgroups_upd %>%
                            dplyr::filter(Degeneracy == 0) %>%
                            dplyr::mutate(discordant = Zea != Erianthus) %>%
                            dplyr::group_by(esm_interval_DA) %>%
                            dplyr::summarise(n_sites = dplyr::n(), n_discordant = sum(discordant), prop_discordant = mean(discordant), 
                                            .groups = "drop")

discordance_plot          = ggplot(discordance_ESM, aes(x = esm_interval_DA, y = prop_discordant)) +
                            geom_col(fill = "grey") +
                            geom_text(aes(label = paste0(round(prop_discordant * 100, 1), "%")), vjust = -0.4, size = 3) +
                            labs(x = "Evolutionary score interval", y = "Discordant outgroups (%)") +
                            theme_bw() +
                            theme(axis.text.x = element_text(angle = 45, hjust = 1))

Outgroup_plots             = ggpubr::ggarrange(DAC_plot_figure, discordance_plot, nrow = 1, ncol = 2, labels = c("B", "C")) 
                                                                               
###############################################################################################################################
#Manuscript figures
###############################################################################################################################

#F1) Conceptual figure

F2   = ggpubr::ggarrange(PCA_cluster_plot, combined_v1_plot, nrow = 1, ncol = 2, labels = c("A", "B"), widths = c(1.25, 2)) 
ggsave(paste0(path_figures, "F2_",submission,".png"), F2, width = 12, height = 4, dpi = 500)

F3   = Final_DFE_plot_ext
ggsave(paste0(path_figures, "F3_",submission,".png"), F3, width = 12, height = 12, dpi = 500)   

F4   = Mean_binned_plot_sub
ggsave(paste0(path_figures, "F4_",submission,".png"), F4, height = 5, width = 8.5, dpi = 500)

F5   = Var_binned_plot_sub
ggsave(paste0(path_figures, "F5_",submission,".png"), F5, height = 5, width = 8.5, dpi = 500)

F6   = Val_binned_plot_sub
ggsave(paste0(path_figures, "F6_",submission,".png"), F6, height = 6, width = 8.5, dpi = 500)  

F7  = Val_within_plot_sub
ggsave(paste0(path_figures, "F7_",submission,".png"), F7, height = 5, width = 10.5, dpi = 500)
                                           
###############################################################################################################################
#Suplementary material
###############################################################################################################################

#allele frequency and esm score, mid point?

S1   = ggpubr::ggarrange(Pheno_plot, Outgroup_plots, nrow = 2, ncol = 1, widths = c(3, 1)) 
ggsave(paste0(path_figures, "S1_",submission,".png"), S1, width = 12, height = 10, dpi = 500)                             

S2   = DFE_discrete_plot_ext
ggsave(paste0(path_figures, "S2_",submission,".png"), S2, width = 12, height = 7, dpi = 500)                             

S3   = SFS_combined_plots
ggsave(paste0(path_figures, "S3_",submission,".png"), S3, width = 12, height = 16, dpi = 500)                             

S4   = Mean_binned_plot
ggsave(paste0(path_figures, "S4_",submission,".png"), S4, height = 6, width = 8, dpi = 500)
 
S5   = Var_binned_plot
ggsave(paste0(path_figures, "S5_",submission,".png"), S5, height = 6, width = 8, dpi = 500)

S6   = Validation_M0_plot
ggsave(paste0(path_figures, "S6_",submission,".png"), S6, height = 5, width = 7, dpi = 500)

S7   = Val_binned_plot  
ggsave(paste0(path_figures, "S7_",submission,".png"), S7, height = 6, width = 7.5, dpi = 500) 

S8   = Val_within_plot                 
ggsave(paste0(path_figures, "S8_",submission,".png"), S8, height = 5, width = 18, dpi = 500) 
 
###############################################################################################################################
#Reviewer response
###############################################################################################################################

R1   = PC_cluster_plot
ggsave(paste0(path_figures, "R1_",submission,".png"), R1, height = 7, width = 8, dpi = 500)  

###############################################################################################################################
#Tables (manuscript)
###############################################################################################################################

#T1
T1   = SFS_param 
write_xlsx(T1, paste0(path_tables,"T1_SFS_parameters.xlsx"))

#T2
T2   = Mean_part_table %>% dplyr::filter(permuted == "no") %>% dplyr::select(-c("permuted")) %>% dplyr::arrange(trait, esm_interval) %>% 
       dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 5))) %>% dplyr::rename(pval_Wald = p_wald, pval_empirical = p_empirical)

write_xlsx(T2, paste0(path_tables,"T2_Mean_partition.xlsx"))

#T3
T3   = Var_part_table %>%
       dplyr::filter(permuted == "no", !is.na(esm_interval)) %>%
       dplyr::select(-permuted) %>%
       dplyr::rename(pval_empirical = p_empirical) %>%
       dplyr::mutate(esm_interval = factor(esm_interval, levels = esm_order)) %>%
       dplyr::arrange(trait, esm_interval) %>%
       dplyr::mutate(dplyr::across(where(is.numeric), ~ signif(.x, 5)))
       
write_xlsx(T3, paste0(path_tables,"T3_Variance_partition.xlsx"))

#T4
T4   = Validation_cluster_table %>%
       dplyr::mutate(esm_interval = factor(as.character(esm_interval), levels = esm_order)) %>%
       dplyr::arrange(trait, esm_interval) %>%
       dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 3))) %>%
       dplyr::rename(genetic_cluster = fold, `prediction accuracy (M0)` = baseline, "improvement in prediction accuracy" = improv)
  
write_xlsx(T4, paste0(path_tables,"T4_Validaton_cluster_specific.xlsx"))

#T5)
T5   = Validation_combined %>% dplyr::filter(permuted == "no") %>%
       dplyr::select(c("trait", "esm_interval", "partition", "mean_accuracy", "se_accuracy", "improv")) %>%
       dplyr::mutate(esm_interval = factor(as.character(esm_interval), levels = esm_order)) %>%
       dplyr::arrange(trait, partition, esm_interval) %>%
       dplyr::mutate(dplyr::across(where(is.numeric), ~ round(.x, 3))) %>% rename("improvement in prediction accuracy" = improv)
       
write_xlsx(T5, paste0(path_tables,"T5_Validaton_across_cluster.xlsx"))

###############################################################################################################################
#Tables (for writing) 
###############################################################################################################################

#sample sizes
cluster_sizes = phenotypes %>% dplyr::group_by(K.Cluster) %>% dplyr::summarise(n_unique_id = dplyr::n_distinct(id), .groups = "drop")
write_xlsx(cluster_sizes, paste0(path_tables,"T0_cluster_sizes.xlsx"))

#Lddecay model output
LDdecay_test_results 
write_xlsx(LDdecay_test_results, paste0(path_tables,"T0_LDdecay.xlsx"))

###############################################################################################################################
###############################################################################################################################
   