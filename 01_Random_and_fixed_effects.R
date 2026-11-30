#############################################################
library(data.table)
library(doParallel)
library(dplyr)
library(foreach)
library(tidyr)
library(tibble)
library(SNPRelate)
library(purrr)
library(readr)
#############################################################        
#A) Paths 
#############################################################

set.seed(0)

path                    = "/home/tasha/backontrack/" 
path_input              = paste0(path, "input/prepared_data/")
path_model_inputs       = paste0(path, "input/model_inputs/")

path_anno               = paste0(path, "input/vcf_annotations/SAP/")
vcf_in                  = paste0(path_anno,  "SAP.imputed_upd.vcf.gz")
GDS_out                 = paste0(path_anno,  "SAP.imputed_upd_biallelic.gds") 

permutation_seeds       = 1:1000 

#############################################################
#B) Load input
############################################################# 

SAP_data                = readRDS(paste0(path_input, "pheno_and_passport.rds"))

SAP_pheno               = SAP_data[["pheno"]]

passport                = SAP_data[["passport"]]

SNPs_missense           = readRDS(paste0(path_input, "Missense_list_v1.rds"))[["Missense_AA_df"]] %>% 
                          dplyr::filter(AA_info >= 0.8, Degeneracy %in% c("0"), !is.na(esm_score)) %>%
                          dplyr::group_by(CHROM_POS) %>%
                          dplyr::filter(dplyr::n_distinct(TRANSCRIPT_ID) == 1) %>%
                          dplyr::ungroup()
                                              
stopifnot(!anyDuplicated(SNPs_missense$CHROM_POS))

print(length(unique(SNPs_missense$CHROM_POS)))

monomorphic_sites       = readRDS(paste0(path_input, "Monomorphic_sites_v1.rds")) 
                          
#############################################################      
#C) Load VCF
############################################################# 

#Function
get_geno                = function(geno_file, snps_vector = NULL, SNPs_position) { 

geno                    = snpgdsGetGeno(geno_file, snp.id = snps_vector, with.id = TRUE, verbose = FALSE)

rownames(geno$genotype) = geno$sample.id

colnames(geno$genotype) = geno$snp.id

geno_ALT                = 2 - geno$genotype 

colnames(geno_ALT)      = SNPs_position$CHROM_POS[match(colnames(geno_ALT), as.character(SNPs_position$snp.id))]  

stopifnot(!anyNA(colnames(geno_ALT)), !anyDuplicated(colnames(geno_ALT)))

return(geno_ALT) }

#Prepare genotype matrices
snpgdsVCF2GDS(vcf_in, GDS_out, method = "biallelic.only")

geno_file               = snpgdsOpen(GDS_out)

SNPs_position           = snpgdsSNPList(geno_file) %>% as.data.frame() %>% dplyr::mutate(CHROM_POS = paste(chromosome, position, sep = "_"))

SNPs_position_MIS       = SNPs_position %>% dplyr::filter(CHROM_POS %in% SNPs_missense$CHROM_POS) 

missing                 = setdiff(SNPs_missense$CHROM_POS, SNPs_position$CHROM_POS)
  
if (length(missing) > 0) warning(length(missing), " missense SNPs not found in GDS")
                         
Geno                    = get_geno(geno_file, snps_vector = NULL, SNPs_position = SNPs_position) 

Geno_MIS                = get_geno(geno_file, snps_vector = SNPs_position_MIS$snp.id, SNPs_position = SNPs_position)

geno_list               = list("Geno" = Geno, "Missense" = Geno_MIS)
saveRDS(geno_list, paste0(path_model_inputs, "Geno_list.rds"))

#############################################################      
#D) Prepare dataframes
############################################################# 

prioritized_SNPs        = SNPs_position_MIS  %>% 
                          dplyr::filter(CHROM_POS %in% colnames(Geno_MIS)) %>% 
                          left_join(SNPs_missense, by = "CHROM_POS") %>% 
                          dplyr::mutate(snp.id       = as.character(snp.id), afreq_REF = afreq, afreq_ALT = (1 - afreq_REF),
                                        esm_score_DA = if_else(ALT == AA, -esm_score, esm_score))
                                        
stopifnot(nrow(prioritized_SNPs) == nrow(SNPs_position_MIS), !anyNA(prioritized_SNPs$esm_score_DA))                                
                                    
saveRDS(prioritized_SNPs, paste0(path_input, "prioritized_SNPs.rds"))

quantiles_vector        = setNames(quantile(prioritized_SNPs[["esm_score_DA"]], probs = seq(0, 1, 0.1), na.rm = TRUE), seq(0, 1, 0.1))

quantiles_labels        = prioritized_SNPs %>%
                          dplyr::mutate(esm_interval_DA = cut(esm_score_DA, breaks = quantiles_vector,
                                        labels = paste0("[",head(round(quantiles_vector, 1), -1), ", ", tail(round(quantiles_vector, 1), -1), ")"),
                                        include.lowest = TRUE, right = FALSE)) %>%
                          dplyr::select(-c(position, allele, GENE_ID, TRANSCRIPT_ID, afreq, afreq_REF, REF, snp.id, chromosome))

saveRDS(quantiles_labels, paste0(path_input, "prioritized_SNPs_intervals.rds"))
    
#############################################################
#E) Prepare random effects (all sites)
#############################################################

#Function
create_GRM = function(geno_list) {

GRM_list   = vector("list", length(geno_list))
scaling_df = data.frame(GRM = names(geno_list), Scaling = NA_real_)

  names(GRM_list) = names(geno_list)

  for (i in seq_along(geno_list)) {

    X = geno_list[[i]]

    p = colMeans(X) / 2

    scaling_df$Scaling[i] = sum(2 * p * (1 - p))

    GRM_list[[i]]         = tcrossprod(scale(X, center = TRUE, scale = FALSE)) / scaling_df$Scaling[i] }

    GRM_list[["Scaling"]] = scaling_df

  GRM_list }

#Run function
GRM_list = create_GRM(geno_list)
saveRDS(GRM_list, paste0(path_model_inputs, "random_effects/GRMs.rds"))

#############################################################
#F) Prepare random effects (prioritized sites)-interval approach
#############################################################

#Function: precompute centered genotypes and per-SNP weights once
prepare_GRM_inputs = function(X) {

  X = as.matrix(X)
  p = colMeans(X) / 2

  list(Z = sweep(X, 2, 2 * p, "-"), w = 2 * p * (1 - p)) }

#Function: GRM for a subset of SNPs
create_GRM = function(prep, cols) {

tcrossprod(prep$Z[, cols, drop = FALSE]) / sum(prep$w[cols]) }

#Function
create_GRM_prioritized = function(input, prep, permute, seed, quantiles) {

  set.seed(seed)

  input_final = input %>%
                dplyr::mutate(POL = if_else(ALT != AA, "ALT", "REF"), esm_score_pol = esm_score_DA)

  if (permute == "yes") {

    input_final = input_final %>%
                  dplyr::group_by(POL) %>%
                  dplyr::mutate(esm_score_perm = esm_score[sample.int(length(esm_score))]) %>%
                  dplyr::ungroup() %>%
                  dplyr::mutate(score = esm_score_perm * ifelse(POL == "ALT", 1, -1))

  } else {

    input_final = input_final %>% dplyr::mutate(score = esm_score_pol)

  }

  GRM_list = list()
  n_bins   = length(quantiles) - 1

  for (i in seq_len(n_bins)) {

    q_interval = paste0("[", names(quantiles)[i], ", ", names(quantiles)[i + 1], ")")

    lo   = quantiles[i]
    hi   = quantiles[i + 1]
    last = i == n_bins

    sites = input_final %>% dplyr::filter(score >= lo, if (last) score <= hi else score < hi)

    GRM_list[[q_interval]] = create_GRM(prep, sites$CHROM_POS) }

  GRM_list }

#Helper function
process_GRMs = function(input, geno_matrix, quantiles) {

  prep = prepare_GRM_inputs(geno_matrix)

  dir.create(paste0(path_model_inputs, "random_effects"), showWarnings = FALSE, recursive = TRUE)

  GRM_list = create_GRM_prioritized(input, prep, "no", 0, quantiles)

  saveRDS(GRM_list, paste0(path_model_inputs, "random_effects/GRMs_DA.rds"))

  chunk_size = 100

  for (i in seq(1, length(permutation_seeds), by = chunk_size)) {

    idx = i:min(i + chunk_size - 1, length(permutation_seeds))

    GRM_list_perm = purrr::map(permutation_seeds[idx], ~ create_GRM_prioritized(input, prep, "yes", .x, quantiles)) %>%
                    purrr::set_names(paste0("perm_", permutation_seeds[idx]))

    saveRDS(GRM_list_perm, paste0(path_model_inputs, "random_effects/GRMs_DA_permuted_", i, "_", max(idx), ".rds"))

    rm(GRM_list_perm)
    gc() } }
    
process_GRMs(prioritized_SNPs, Geno_MIS, quantiles_vector)

#############################################################

Geno_MIS     = as.matrix(Geno_MIS)
p            = colMeans(Geno_MIS) / 2
w            = 2 * p * (1 - p)

GRM_scaling  = vector("numeric", length(quantiles_vector) - 1)

for (i in seq_len(length(quantiles_vector) - 1)) {

  lo    = quantiles_vector[i]
  hi    = quantiles_vector[i + 1]
  last  = i == length(quantiles_vector) - 1

  sites          = prioritized_SNPs %>% dplyr::filter(esm_score_DA >= lo, if (last) esm_score_DA <= hi else esm_score_DA < hi)

  GRM_scaling[i] = sum(w[sites$CHROM_POS]) }

  names(GRM_scaling) = paste0("[", names(quantiles_vector)[-length(quantiles_vector)], ", ", names(quantiles_vector)[-1], ")")
  
GRM_scaling_df   = GRM_scaling %>% as.data.frame() %>% rownames_to_column("component") %>% rename("scaling" = ".")

#
p = colMeans(Geno) / 2
w = 2 * p * (1 - p)

GRM_scaling_df  = GRM_scaling_df %>% dplyr::bind_rows(data.frame(component = "G", scaling = sum(w)))

saveRDS(GRM_scaling_df, paste0(path_model_inputs, "random_effects/GRM_scaling_DA.rds"))

#############################################################
#G) Prepare fixed effects (prioritized sites)-interval approach
#############################################################
                                              
#Function
prepare_loads = function(input, geno_matrix) {

  D         = geno_matrix[, input$CHROM_POS, drop = FALSE]
  flip      = input$AA == input$ALT
  D[, flip] = 2 - D[, flip]

  list(D = D, G = rowSums(D)) }

#Function
compute_loads = function(input, prep, permute, seed, quantiles) {

  set.seed(seed)

  input_final = input %>%
                dplyr::mutate(POL = if_else(ALT != AA, "ALT", "REF"), esm_score_pol = esm_score_DA)

  if (permute == "yes") {

    input_final = input_final %>%
                  dplyr::group_by(POL) %>%
                  dplyr::mutate(esm_score_perm = esm_score[sample.int(length(esm_score))]) %>%
                  dplyr::ungroup() %>%
                  dplyr::mutate(score = esm_score_perm * ifelse(POL == "ALT", 1, -1))

  } else {

    input_final = input_final %>% dplyr::mutate(score = esm_score_pol)

  }

  n_bins   = length(quantiles) - 1
  load_G   = data.frame(id = names(prep$G), G = prep$G)
  out_list = vector("list", n_bins)

  for (i in seq_len(n_bins)) {

    lo   = quantiles[i]
    hi   = quantiles[i + 1]
    last = i == n_bins

    esm_interval = paste0("[", round(lo, 1), ", ", round(hi, 1), ")")
    q_interval   = paste0("[", names(quantiles)[i], ", ", names(quantiles)[i + 1], ")")

    sites        = input_final %>% dplyr::filter(score >= lo, if (last) score <= hi else score < hi)

    out_list[[i]]= data.frame(id = rownames(prep$D), P = rowSums(prep$D[, sites$CHROM_POS, drop = FALSE]),
                              esm_interval = esm_interval, q_interval = q_interval,sites = length(unique(sites$CHROM_POS)),
                              permute = permute, permutation_seed = paste0("perm_", seed)) }

  dplyr::bind_rows(out_list) %>% dplyr::left_join(load_G, by = "id") }

#Helper function
process_loads = function(input, geno_matrix, quantiles) {

  prep = prepare_loads(input, geno_matrix)

  dir.create(paste0(path_model_inputs, "fixed_effects"), showWarnings = FALSE, recursive = TRUE)

  GW_loads = compute_loads(input, prep, "no", 0, quantiles)
  saveRDS(GW_loads, paste0(path_model_inputs, "fixed_effects/GW_load_DA.rds"))

  GW_loads_perm = purrr::map_dfr(permutation_seeds, ~ compute_loads(input, prep, "yes", .x, quantiles))
  saveRDS(GW_loads_perm, paste0(path_model_inputs, "fixed_effects/GW_load_DA_permuted.rds")) }

process_loads(prioritized_SNPs, Geno_MIS, quantiles_vector)

#############################################################
#H) Prepare random and fixed effects weighted approach
#############################################################
 
permutation_seeds       = 1:100 

############################################################# 
### Random effects

# Normalize |score| to [0, 1] so weights are non-negative
normalize_scores = function(x) {
 
  a = abs(x)
 (a - min(a, na.rm = TRUE)) / (max(a, na.rm = TRUE) - min(a, na.rm = TRUE)) }
 
# Weighted GRM: G = Z diag(omega) Z' / sum(omega * 2p(1-p))
create_GRM_weighted = function(prep, cols, omega) {

  Zw = sweep(prep$Z[, cols, drop = FALSE], 2, sqrt(omega), "*")
  
  tcrossprod(Zw) / sum(omega * prep$w[cols]) }

# Per-SNP weights: normalize once, optionally permute within polarity group
get_weights = function(input, permute = FALSE, seed = NULL) {

  omega = normalize_scores(input$esm_score_DA)

  if (permute) {
  
  set.seed(seed)
  
  pol   = ifelse(input$ALT != input$AA, "ALT", "REF")
  
  omega = ave(omega, pol, FUN = function(s) s[sample.int(length(s))]) }
  
  omega }

process_GRMs = function(input, geno_matrix, seeds) {

  prep     = prepare_GRM_inputs(geno_matrix)
  cols     = match(input$CHROM_POS, colnames(geno_matrix))
  stopifnot(!anyNA(cols), !anyNA(input$esm_score_DA))

  GRM_list = c(list(observed = create_GRM_weighted(prep, cols, get_weights(input))),
             purrr::set_names(purrr::map(seeds, ~ create_GRM_weighted(prep, cols, get_weights(input, TRUE, .x))), paste0("perm_", seeds)))

  out_dir  = paste0(path_model_inputs, "random_effects/")
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  saveRDS(GRM_list, paste0(out_dir, "GRMs_DA_weighted.rds"))

  invisible(GRM_list) }

process_GRMs(prioritized_SNPs, Geno_MIS, permutation_seeds)

############################################################# 
### Fixed effects

#Function
get_scores      = function(input, permute, seed) {

  set.seed(seed)

  input_final   = input %>% dplyr::mutate(POL = if_else(ALT != AA, "ALT", "REF"))

  if (permute == "yes") {

  input_final   = input_final %>% dplyr::group_by(POL) %>%
                  dplyr::mutate(esm_score_perm = esm_score[sample.int(length(esm_score))]) %>% dplyr::ungroup() %>%
                  dplyr::mutate(score = esm_score_perm * ifelse(POL == "ALT", 1, -1))

  } else {

  input_final   = input_final %>% dplyr::mutate(score = esm_score_DA)

  }

  input_final   = input_final %>% dplyr::mutate(score_norm = score / max(abs(score)))

  input_final$score_norm }

#Function
compute_weighted_loads = function(input, prep, permute, seed) {

  score                = get_scores(input, permute, seed)

  stopifnot(length(score) == ncol(prep$D), !anyNA(score))

  data.frame(id = rownames(prep$D),W = as.numeric(prep$D %*% score), G = prep$G, sites = length(score),
             permute = permute, permutation_seed = paste0("perm_", seed)) }

#Helper function
process_weighted_loads = function(input, geno_matrix) {

  prep = prepare_loads(input, geno_matrix)

  W_loads = compute_weighted_loads(input, prep, "no", 0)
  saveRDS(W_loads, paste0(path_model_inputs, "fixed_effects/GW_weighted_load_DA.rds"))

  W_loads_perm = purrr::map_dfr(permutation_seeds, ~ compute_weighted_loads(input, prep, "yes", .x))
  saveRDS(W_loads_perm, paste0(path_model_inputs, "fixed_effects/GW_weighted_load_DA_permuted.rds")) }

process_weighted_loads(prioritized_SNPs, Geno_MIS)

#############################################################
#I) Determine SNPs with MAF above lower threshold -> LD decay analysis
#############################################################

MAF_across = 0.05
MAF_within = 0.01

# Samples: non-NA cluster and present in Geno
sample_clusters = setNames(passport$K.Cluster, passport$id)
sample_clusters = sample_clusters[!is.na(sample_clusters)]
valid_samples   = intersect(rownames(Geno), names(sample_clusters))

# Genotypes for valid samples, all candidate SNPs (before any MAF filtering)
candidate_snps  = intersect(SNPs_position$CHROM_POS, colnames(Geno))
Geno_cand       = Geno[valid_samples, candidate_snps, drop = FALSE]

# REF frequency recomputed on exactly the samples used downstream
REF_freq_valid  = colMeans(Geno_cand, na.rm = TRUE) / 2

SNPs_position_across = SNPs_position %>%
                       dplyr::filter(CHROM_POS %in% candidate_snps) %>%
                       dplyr::mutate(chromosome = as.character(chromosome),
                                     REF_freq = unname(REF_freq_valid[CHROM_POS]),
                                     ALT_freq = 1 - REF_freq) %>%
                       dplyr::filter(REF_freq > MAF_across, ALT_freq > MAF_across)

Geno_sub             = Geno_cand[, SNPs_position_across$CHROM_POS, drop = FALSE]

sample_clusters_dt   = data.table(ID = names(sample_clusters), K.Cluster = sample_clusters)
geno_dt              = data.table(ID = rownames(Geno_sub), Geno_sub)
geno_dt              = merge(geno_dt, sample_clusters_dt, by = "ID")

AF_dt                = geno_dt[, lapply(.SD, \(x) mean(x, na.rm = TRUE) / 2), by = K.Cluster,
                      .SDcols = setdiff(names(geno_dt), c("ID", "K.Cluster"))]

MAF_pr_cluster       = melt(AF_dt, id.vars = "K.Cluster", variable.name = "CHROM_POS", value.name = "AF")

SNPs_to_keep         = MAF_pr_cluster %>%
                       dplyr::group_by(CHROM_POS) %>%
                       dplyr::filter(all(pmin(AF, 1 - AF) > MAF_within)) %>% dplyr::ungroup() %>%
                       dplyr::pull(CHROM_POS) %>% as.character()

SNPs_position_within = SNPs_position_across %>% dplyr::filter(CHROM_POS %in% SNPs_to_keep)

input_LD_list = list("Geno_LD"     = Geno[, unique(c(prioritized_SNPs$CHROM_POS, SNPs_position_across$CHROM_POS))],
                     "SNPs_across" = SNPs_position_across,
                     "SNPs_within" = SNPs_position_within)

saveRDS(input_LD_list, paste0(path_input, "Input_LD_list.rds"))

#############################################################
#J) Run PCA and extract PCs and prepare dataframe
#############################################################

PCs_geno                = prcomp(Geno, center = T, scale = F)[c("x", "sdev")]

PCs_unscaled            = PCs_geno$x %>% as.data.frame() %>% dplyr::select(c("PC1", "PC2", "PC3")) %>% rownames_to_column("id")

phenotypes              = SAP_pheno %>% as.data.frame() %>% 
                          dplyr::rename("id" = "ID") %>% 
                          left_join(passport, by = "id") %>% 
                          left_join(PCs_unscaled, by = "id") %>% 
                          pivot_longer(cols = c("Amylose", "Fat", "Cal.g", "Starch", "Protein", "DTA", "PH", "GN", "GW", "GY", "FLH", "PL", "BL"), 
                          names_to = "trait", values_to = "phenotype") %>%  
                          dplyr::filter(id %in% rownames(Geno) & !is.na(K.Cluster)) %>% 
                          dplyr::mutate(K.Cluster = as.character(K.Cluster),
                                        id        = as.character(id)) %>% split(.$trait)
                                        
saveRDS(PCs_geno, paste0(path_input, "PCA_data.rds"))                                                                 
saveRDS(phenotypes, paste0(path_input, "Phenotypes.rds"))

#############################################################
#K) Determine distribution of esm scores for monomorphic sites 
#############################################################  

#Codons and aminoacids table
Codons_DNA              = tibble::tribble(~codon, ~amino_acid,
                          "TTT", "F", "TTC", "F", "TTA", "L", "TTG", "L",
                          "CTT", "L", "CTC", "L", "CTA", "L", "CTG", "L",
                          "ATT", "I", "ATC", "I", "ATA", "I", "ATG", "M",
                          "GTT", "V", "GTC", "V", "GTA", "V", "GTG", "V",
                          "TCT", "S", "TCC", "S", "TCA", "S", "TCG", "S",
                          "CCT", "P", "CCC", "P", "CCA", "P", "CCG", "P",
                          "ACT", "T", "ACC", "T", "ACA", "T", "ACG", "T",
                          "GCT", "A", "GCC", "A", "GCA", "A", "GCG", "A",
                          "TAT", "Y", "TAC", "Y", "TAA", "Stop", "TAG", "Stop",
                          "CAT", "H", "CAC", "H", "CAA", "Q", "CAG", "Q",
                          "AAT", "N", "AAC", "N", "AAA", "K", "AAG", "K",
                          "GAT", "D", "GAC", "D", "GAA", "E", "GAG", "E",
                          "TGT", "C", "TGC", "C", "TGA", "Stop", "TGG", "W",
                          "CGT", "R", "CGC", "R", "CGA", "R", "CGG", "R",
                          "AGT", "S", "AGC", "S", "AGA", "R", "AGG", "R",
                          "GGT", "G", "GGC", "G", "GGA", "G", "GGG", "G")

#Generate ALT amino acids for a REF codon; returns NULL unless the site is 0-fold degenerate
generate_codons = function(codon) {

    codon_split = strsplit(codon, NULL)[[1]]
    position    = grep("[A-Z]", codon_split)
    if (length(codon_split) != 3 || length(position) != 1) return(NULL)

  ref_base   = codon_split[position]
  
  alt_bases  = setdiff(c("A", "C", "G", "T"), ref_base)
  
  alt_codons = vapply(alt_bases, function(b) {
  
  x = codon_split; x[position] = b
  
  toupper(paste(x, collapse = "")) }, character(1), USE.NAMES = FALSE)

  ref_aa = Codons_DNA$amino_acid[match(toupper(codon), Codons_DNA$codon)]
  alt_aa = Codons_DNA$amino_acid[match(alt_codons, Codons_DNA$codon)]

  # Skip codons with stop-loss sites
  if (anyNA(c(ref_aa, alt_aa)) || ref_aa == "Stop") return(NULL)

  if (all(alt_aa != ref_aa)) unique(alt_aa) else NULL
  }

# Lookup of REF codon -> ALT amino acid (stop-gain alternatives dropped)
codons = unique(unlist(lapply(monomorphic_sites, \(x) unique(x$REF_codon))))

codon_lookup = data.table::rbindlist(lapply(codons, function(codon) {
  aa = generate_codons(codon)
  if (!is.null(aa)) data.table::data.table(REF_codon = codon, ALT_aminoacid = aa)
}))

stopifnot("No 0-fold degenerate codons found" = nrow(codon_lookup) > 0)
codon_lookup = codon_lookup[ALT_aminoacid != "Stop"]

# Join sites to their possible ALT amino acids (no modification by reference)
Site_mutations = function(sites, codon_lookup) {
  data.table::as.data.table(sites)[codon_lookup, on = .(REF_codon, ALT_aminoacid), nomatch = NULL]
}

# Mean ESM score per site (Identifier), computed once per chromosome
output_list = lapply(names(monomorphic_sites), function(chr) {
  message("Chromosome: ", chr)

  Site_mutations(monomorphic_sites[[chr]], codon_lookup)[
    !is.na(esm_score),
    .(CHROM_POS      = data.table::first(CHROM_POS),
      TRANSCRIPT_ID  = data.table::first(TRANSCRIPT_ID),
      esm_score_mean = mean(esm_score)),
    by = Identifier]
})

Monomorphic_df = data.table::rbindlist(output_list)

# Keep only sites that map to a single transcript
valid_sites = Monomorphic_df[, .(n_transcripts = data.table::uniqueN(TRANSCRIPT_ID)), by = CHROM_POS][
  n_transcripts == 1, CHROM_POS]

Monomorphic_filtered_df = Monomorphic_df[CHROM_POS %in% valid_sites]

saveRDS(Monomorphic_filtered_df, paste0(path_input, "Monomorphic_sites_esm_scores_mean_df.rds"))

#############################################################  
snpgdsClose(geno_file) 
#############################################################    