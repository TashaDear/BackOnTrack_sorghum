#############################################################
library("data.table")
library("dplyr")
library("SNPRelate")
library("foreach")
library("doParallel")
library("foreach")
library("doParallel")
registerDoParallel(30)
#############################################################        
#A) Paths 
#############################################################

set.seed(0)
submission              = "submission2"

path                    = "/home/tasha/backontrack/" 
path_input              = paste0(path, "input/prepared_data/")
path_model_inputs       = paste0(path, "input/model_inputs/")
path_output             = paste0(path, "output/LDdecay/")
        
#############################################################        
#B) Load input
#############################################################

cluster_info            = readRDS(paste0(path_input, "Phenotypes.rds")) %>% do.call(rbind,.) %>% distinct(id, K.Cluster) %>%
                          dplyr::mutate(K.Cluster = as.factor(K.Cluster))
                          
Geno                    = readRDS(paste0(path_model_inputs, "Geno_list.rds"))[["Geno"]][cluster_info$id,] 
G                       = readRDS(paste0(path_model_inputs , "random_effects/GRMs.rds"))[["Geno"]][cluster_info$id, cluster_info$id] 

pair_1                  = readRDS(paste0(path_input, "Missense_list_v1.rds"))[["Missense_AA_df"]] %>% 
                          dplyr::filter(AA_info >= 0.8, Degeneracy %in% c("0", "4")) %>%
                          dplyr::group_by(CHROM_POS) %>%
                          dplyr::filter(dplyr::n_distinct(TRANSCRIPT_ID) == 1) %>%
                          dplyr::ungroup() %>%
                          dplyr::filter(CHROM_POS %in% colnames(Geno)) 
                          
ALT_freq                = colMeans(Geno[, unique(pair_1$CHROM_POS), drop = FALSE], na.rm = TRUE) / 2

pair_1                  = pair_1 %>%
                          dplyr::mutate(ALT_freq     = unname(ALT_freq[CHROM_POS]),
                                        derived      = dplyr::case_when(AA == REF ~ ALT, AA == ALT ~ REF, TRUE ~ NA_character_),
                                        derived_freq = dplyr::case_when(AA == REF ~ ALT_freq, AA == ALT ~ 1 - ALT_freq, TRUE ~ NA_real_)) 

pair_2                  = readRDS(paste0(path_input, "Input_LD_list.rds"))[["SNPs_within"]] %>% 
                          rename("CHROM" = "chromosome") %>% sample_frac(0.25) %>%
                          dplyr::filter(CHROM_POS %in% colnames(Geno)) 
                          
saveRDS(pair_1, paste0(path_output, "Focus_snps.rds"))

#############################################################        
#C) Functions
#############################################################

invSqrt= function(mat, tol = 1e-8) {

  ED   = eigen(mat, symmetric = TRUE)

  keep = ED$values > tol * max(ED$values)

  ED$vectors[, keep] %*% diag(1 / sqrt(ED$values[keep])) %*% t(ED$vectors[, keep]) }

#############################################################        
#D) Prepare matrices
#############################################################

stopifnot(identical(rownames(Geno), rownames(G)))
stopifnot(identical(rownames(G), colnames(G)))

Q                       = prcomp(Geno, center = TRUE, scale. = FALSE)$x[, 1:3, drop = FALSE]
Q                       = cbind(Intercept = 1, Q)
genotypes               = rownames(Q)
n                       = length(genotypes)
diag(G) = diag(G) + 1e-5

# Projection matrices
P                       = list()

#Int (no adjustment)
P[["Int"]]              = diag(n) - matrix(1, nrow=n, ncol=n)/n

#PCs
P[["Q"]]                = diag(n) - Q %*% solve(crossprod(Q)) %*% t(Q)

#PCs + Kernel
Ginv                    = solve(G)
H                       = Q %*% solve(t(Q) %*% Ginv %*% Q) %*% t(Q) %*% Ginv
P[["Q+K"]]              = invSqrt(G) %*% (diag(n) - H)

#
cluster_info            = cluster_info[match(genotypes, cluster_info$id), ]
stopifnot(identical(cluster_info$id, genotypes))
C                       = model.matrix(~ K.Cluster, data = cluster_info)
H                       = C %*% solve(t(C) %*% Ginv %*% C) %*% t(C) %*% Ginv
P[["K+C"]]              = invSqrt(G) %*% (diag(n) - H)

#
max_dist                = 50000

#############################################################
#E) LD across samples 
#############################################################

output = list()

for (chrom in unique(pair_1$CHROM)) {
  print(chrom)

  pair_1_upd = pair_1 %>% filter(CHROM == chrom)
  pair_2_upd = pair_2 %>% filter(CHROM == chrom)

  X_raw = Geno[, unique(c(pair_1_upd$CHROM_POS, pair_2_upd$CHROM_POS))]

  X_adj_list = lapply(P, function(Pm) { Xa = Pm %*% X_raw 
  
               scale(Xa, center = FALSE, scale = sqrt(colSums(Xa^2))) })

  temp_results = foreach(i = pair_1_upd$CHROM_POS, .combine = "rbind", .packages = "SNPRelate" ) %dopar% {

    pos_i      = pair_1_upd %>% dplyr::filter(CHROM_POS == i) %>% pull(POS) %>% as.numeric()

    nearby_snps= pair_2_upd %>% dplyr::filter(position >= pos_i - max_dist, position <= pos_i + max_dist, CHROM_POS != i)

    ld_list    = lapply(names(P), function(adj) {
         
         X_adj = X_adj_list[[adj]]

          temp = lapply(nearby_snps$CHROM_POS, function(j) {

         pos_j = nearby_snps %>% dplyr::filter(CHROM_POS == j) %>% pull(position)

             r = sum(X_adj[, i] * X_adj[, j])
             r = min(max(r, -1), 1)

        data.frame(adjustment = adj, CHROM = chrom, CHROM_POS = i, D = abs(pos_i - pos_j), r = r, r2 = r^2) })
         
        bind_rows(temp) })

        bind_rows(ld_list) }

  temp_split = split(temp_results, temp_results$adjustment)

  for (adj in names(temp_split)) {
    
  output[[adj]] = bind_rows(output[[adj]], temp_split[[adj]]) }}

saveRDS(output, paste0(path_output, "LD_prioritized_", submission, ".rds"))

#############################################################
  