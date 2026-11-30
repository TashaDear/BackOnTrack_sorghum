#############################################################
library("dplyr")
library("tidyverse")
library("MM4LMM") 
#############################################################
#A) Paths 
#############################################################

set.seed(0) 
cores              = 38
submission         = "submission2"

path               = "/home/tasha/backontrack/"
path_input         = paste0(path, "input/")
path_output        = paste0(path, "output/mean_partition/")
 
data_list          = readRDS(paste0(path_input, "prepared_data/Phenotypes.rds"))
G_GRM              = readRDS(paste0(path_input, "model_inputs/random_effects/GRMs.rds"))[["Geno"]]
loads_unperm       = readRDS(paste0(path_input, "model_inputs/fixed_effects/GW_load_DA.rds"))
loads_perm         = readRDS(paste0(path_input, "model_inputs/fixed_effects/GW_load_DA_permuted.rds")) 
                                                         
#############################################################
#B) Create function to determine effect of prioritized variants (unpermuted)
#############################################################

run_model       = function(X_model, loads) {
  
   final_output = data.frame()
           
   for (current_trait in names(data_list)) {
   print(current_trait)
         
   data_subset     = data_list[[current_trait]] %>% drop_na(phenotype) %>% 
                     dplyr::mutate(id = as.character(id), K.Cluster = as.factor(K.Cluster))
   
   X               = as.formula(paste("phenotype ~ G + P +", ifelse(X_model == "PCs", "PC1 + PC2 + PC3", "K.Cluster")))
      
   meta            = list("trait" = current_trait, "permuted" = "no", "permutation" = "0")                  
                             
       for (current_interval in unique(loads$esm_interval)) {
       
       data_updated = data_subset %>% left_join(dplyr::filter(loads, esm_interval == current_interval), by = "id")
   
       V_list       = list("G" = G_GRM[data_updated$id, data_updated$id], "error" = diag(1, nrow(data_updated))) 
          
       out          = MMEst(Y = data_updated$phenotype, Cofactor = data_updated, formula = X, Method = "Reml", VarList = V_list, NbCores = cores)

       Beta            = out$NullModel$Beta
       Sigma           = out$NullModel$VarBeta
       colnames(Sigma) = rownames(Sigma)
       sig_P           = aod::wald.test(Sigma = Sigma, b = Beta, Terms = which(names(Beta) == "P"))$result$chi2["P"]

       temp_output     = data.frame("sig" = sig_P, "effect" = Beta["P"], "se" = sqrt(Sigma["P", "P"])) %>% 
                         dplyr::mutate(!!! c(meta, list("q_interval" = unique(data_updated$q_interval), "esm_interval" = current_interval))) 

       final_output    = bind_rows(final_output, temp_output) }}
   
       saveRDS(final_output, paste0(path_output, "Mean_partition_",X_model, "_", submission,".rds")) }
   
#############################################################

run_model("PCs", loads_unperm)
run_model("Cluster", loads_unperm)

#############################################################
#C) Create function to determine effect of prioritized variants (permuted)
#############################################################

run_perm_model  = function(X_model, loads) {

   final_output = data.frame()
        
   for(current_trait in names(data_list)) {
   print(current_trait)
         
   data_subset  = data_list[[current_trait]] %>% 
                  dplyr::mutate(id = as.character(id)) %>% drop_na(phenotype) %>% 
                  dplyr::mutate(K.Cluster = as.factor(K.Cluster))
   
   X            = as.formula(paste("phenotype ~ G + P +", ifelse(X_model == "PCs", "PC1 + PC2 + PC3", "K.Cluster")))                  
   
       for(current_interval in unique(loads$esm_interval)) {
        
       V_list        = list("G" = G_GRM[data_subset$id, data_subset$id], "error" = diag(1, nrow(data_subset))) 
   
       loads_upd     = loads %>% dplyr::filter(esm_interval == current_interval)
        
       perm_list     = loads_upd %>% 
                       dplyr::select(c("id", "G", "P", "permutation_seed")) %>% split(.$permutation_seed) %>%
                       lapply(function(input) { rownames(input) <- NULL
                       mat <- input %>% column_to_rownames("id") %>% dplyr::select(-permutation_seed) %>% as.matrix()
                       mat[data_subset$id, , drop = FALSE] })

       result        = tryCatch({

       out = MMEst(Y = data_subset$phenotype, Cofactor = data_subset, X = perm_list, formula = X, Method = "Reml", VarList = V_list, NbCores = cores)

                  lapply(names(out), function(current_permute) {

                  Beta            = out[[current_permute]]$Beta
                  Sigma           = out[[current_permute]]$VarBeta
                  colnames(Sigma) = rownames(Sigma)

                  sig_P           = aod::wald.test(Sigma = Sigma, b = Beta, Terms = which(names(Beta) %in% c("P")))$result$chi2["P"]

       data.frame("trait" = current_trait, "sig" = sig_P, "effect" = Beta["P"], "se" = sqrt(Sigma["P", "P"]), 
                  "permuted" = "yes", "permutation" = current_permute, 
                  "q_interval" = unique(loads_upd$q_interval), "esm_interval" = current_interval) }) }, 
                  error = function(e) { cat("Error:", e$message, "\n")
       return(NULL) })
         
       final_output   = bind_rows(final_output, result) }}
   
       saveRDS(final_output, paste0(path_output, "Mean_partition_",X_model, "_permuted_", submission,".rds")) }
       
#############################################################

run_perm_model("PCs", loads_perm)

#############################################################