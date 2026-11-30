#############################################################
library("dplyr")
library("tidyverse")
library("MM4LMM") 
#############################################################
#A) Paths, input and parameters
############################################################# 

cores                 = 38
submission            = "submission2"

path                  = "/home/tasha/backontrack/"
path_input            = paste0(path, "input/")
path_output           = paste0(path, "output/variance_partition/")
 
data_list             = readRDS(paste0(path_input, "prepared_data/Phenotypes.rds"))

loads                 = readRDS(paste0(path_input, "model_inputs/fixed_effects/GW_load_DA.rds")) %>% distinct(id, G)

G_GRM                 = readRDS(paste0(path_input, "model_inputs/random_effects/GRMs.rds"))[["Geno"]]
P_GRM_unperm          = readRDS(paste0(path_input, "model_inputs/random_effects/GRMs_DA.rds"))
P_GRM_perm_files      = list.files(paste0(path_input, "model_inputs/random_effects/"), pattern = "^GRMs_DA_permuted_.*\\.rds$", full.names = TRUE
                        )[order(as.numeric(sub(".*_(\\d+)_\\d+\\.rds$", "\\1", basename(list.files(paste0(path_input, "model_inputs/random_effects/"),
                        pattern = "^GRMs_DA_permuted_.*\\.rds$", full.names = TRUE)))))]

#Remove for extended run
starts               = as.numeric(sub(".*_(\\d+)_\\d+\\.rds$", "\\1", basename(P_GRM_perm_files)))                       
P_GRM_perm_files     = P_GRM_perm_files[starts <= 1000][order(starts[starts <= 1000])]

#############################################################
#B) Create function to extract likelihood (unpermuted)
#############################################################

run_models      = function(X_model, P_GRM_list) {

llik_output     = data.frame()
sigma_output    = data.frame()
    
 for (current_trait in names(data_list)) {
 print(current_trait)
    
 data_subset    = data_list[[current_trait]] %>% 
                  dplyr::mutate_at(vars("id"), as.character) %>% drop_na(phenotype) %>% 
                  left_join(loads, by = "id") %>% 
                  dplyr::mutate(K.Cluster = as.factor(K.Cluster))
                  
 X              = as.formula(paste("phenotype ~ G +", ifelse(X_model == "PCs", "PC1 + PC2 + PC3", "K.Cluster")))

 Z_error        = diag(1, nrow(data_subset))

 G_GRM_ext      = G_GRM[data_subset$id, data_subset$id]
    
 M0_list        = list("G" = G_GRM_ext, "error" = Z_error) 
                       
 M0_meta        = list("trait" = current_trait, "permuted" = "no", "permutation" = "0", "q_interval" = "baseline", "model" = "M0")
                      
 out_M0         = MMEst(Y = data_subset$phenotype, Cofactor = data_subset, Method = "Reml", formula = X, VarList = M0_list, NbCores = cores)$NullModel
            
 M0_llik_output = out_M0$`LogLik (Reml)` %>% as.data.frame() %>% rename(llik = ".") %>% dplyr::mutate(!!!M0_meta)
                  
 llik_output    = rbind(M0_llik_output, llik_output)
      
 M0_sigma_output= out_M0$Sigma2 %>% as.data.frame() %>% rename(sigma = ".") %>% rownames_to_column("component") %>% dplyr::mutate(!!!M0_meta)
                  
 sigma_output   = rbind(M0_sigma_output, sigma_output)
                                              
      for(current_interval in names(P_GRM_list)) {
                    
      P_GRM_ext       = P_GRM_list[[current_interval]][data_subset$id, data_subset$id]
        
      M1_list         = list("G" = G_GRM_ext, "P" = P_GRM_ext, "error" = Z_error)

      M1_meta         = list("trait" = current_trait, "permuted" = "no", "permutation" = "0", "q_interval" = current_interval, "model" = "M1")
        
       tryCatch({

       out_M1          = MMEst(Y = data_subset$phenotype, Cofactor = data_subset, Method = "Reml",
                         formula = X, VarList = M1_list, NbCores = cores)$NullModel

       llik_output     = bind_rows(llik_output, bind_rows(tibble(llik = out_M1$`LogLik (Reml)`)) %>% dplyr::mutate(!!!M1_meta))

       sigma_temp      = out_M1$Sigma2 %>% as.data.frame() %>% rownames_to_column("component") %>% 
                         setNames(c("component", "sigma")) %>% dplyr::mutate(!!!M1_meta)

       sigma_output    = rbind(sigma_output, sigma_temp) }, error = function(e) { cat("Error:", e$message, "\n") }) }}
  
       saveRDS(llik_output,  paste0(path_output, "Likelihoods_unpermuted_",X_model,"_",submission,".rds"))
       saveRDS(sigma_output, paste0(path_output, "Variance_components_unpermuted_", X_model,"_",submission,".rds"))  }

#############################################################
       
run_models("PCs", P_GRM_unperm)
run_models("Cluster", P_GRM_unperm)

#############################################################
#C) Create function to extract likelihood (permuted)
#############################################################
  
llik_output   = data.frame()
sigma_output  = data.frame()

 for (P_GRM_perm_file in P_GRM_perm_files) {
 
 print(paste0("Reading: ", gsub("_", ":", sub("^GRMs_DA_permuted_", "", sub("\\.rds$", "", basename(P_GRM_perm_file))))))

 P_GRM_chunk = readRDS(P_GRM_perm_file)
  
   for(current_trait in names(data_list)) {
    
   data_subset  = data_list[[current_trait]] %>% 
                  dplyr::mutate_at(vars("id"), as.character) %>% 
                  drop_na(phenotype) %>% left_join(loads, by = "id") %>%
                  dplyr::mutate(K.Cluster = as.factor(K.Cluster))
    
   X            = as.formula("phenotype ~ G + PC1 + PC2 + PC3")

   Z_error      = diag(1, nrow(data_subset))

   G_GRM_ext    = G_GRM[data_subset$id, data_subset$id]
                         
       for(current_permute in names(P_GRM_chunk)) {
                   
       P_GRM_perm_list = P_GRM_chunk[[current_permute]]
                
          for(current_interval in names(P_GRM_perm_list)) {
          
          meta      = list("trait" = current_trait, permuted = "yes", "permutation" = current_permute, "q_interval" = current_interval, "model" = "M1")
        
          P_GRM_ext  = P_GRM_perm_list[[current_interval]][data_subset$id, data_subset$id]
        
          M1_list    = list("G" = G_GRM_ext, "P" = P_GRM_ext, "error" = Z_error)
        
          tryCatch({

                     out_M1       = MMEst(Y = data_subset$phenotype, Cofactor = data_subset, 
                                    Method = "Reml", formula = X, VarList = M1_list, NbCores = cores)$NullModel

                     llik_output  = bind_rows(llik_output, bind_rows(tibble(llik = out_M1$`LogLik (Reml)`)) %>% dplyr::mutate(!!!meta))
                     
                     sigma_output = bind_rows(sigma_output, bind_rows(tibble(component = names(out_M1$Sigma2), sigma = out_M1$Sigma2))) %>%
                                    dplyr::mutate(!!!meta) }, error = function(e) { cat("Error:", e$message, "\n") }) }}}
                                    
        rm(P_GRM_chunk)
        
        gc() }
  
        saveRDS(llik_output,  paste0(path_output, "Likelihoods_permuted_PCs_",submission,".rds"))
        saveRDS(sigma_output, paste0(path_output, "Variance_components_permuted_PCs_",submission,".rds")) 
         
#############################################################