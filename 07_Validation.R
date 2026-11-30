#############################################################
library("dplyr")
library("foreach")
library("MM4LMM")
library("purrr")
library("qgg")
library("tibble")
library("tidyr")
#############################################################
#A) Paths, input and parameters
#############################################################

cores              = 38
submission         = "submission2"

path_input         = "/home/tasha/backontrack/input/"
path_output        = "/home/tasha/backontrack/output/validation/"
 
data_list          = readRDS(file.path(path_input, "prepared_data", "Phenotypes.rds")) %>% do.call(rbind, .) %>% 
                     dplyr::mutate(genetic_cluster = as.character(K.Cluster)) %>%
                     drop_na(phenotype, K.Cluster) %>%  
                     split(.$trait)
                     
G_GRM              = readRDS(paste0(path_input, "model_inputs/random_effects/GRMs.rds"))[["Geno"]]  

#Unpermuted
loads              = readRDS(paste0(path_input, "model_inputs/fixed_effects/GW_load_DA.rds"))  

P_GRM_list         = readRDS(paste0(path_input, "model_inputs/random_effects/GRMs_DA.rds"))   

#Permuted
loads_perm         = readRDS(paste0(path_input, "model_inputs/fixed_effects/GW_load_DA_permuted.rds"))

P_GRM_perm_files   = list.files(paste0(path_input, "model_inputs/random_effects/"), pattern = "^GRMs_DA_permuted_.*\\.rds$", full.names = TRUE
                     )[order(as.numeric(sub(".*_(\\d+)_\\d+\\.rds$", "\\1", basename(list.files(paste0(path_input, "model_inputs/random_effects/"),
                     pattern = "^GRMs_DA_permuted_.*\\.rds$", full.names = TRUE)))))]
                     
#Remove for extended run
starts               = as.numeric(sub(".*_(\\d+)_\\d+\\.rds$", "\\1", basename(P_GRM_perm_files)))                       
P_GRM_perm_files     = P_GRM_perm_files[starts <= 1000][order(starts[starts <= 1000])]
                                                                                                                    
#############################################################
#B) Helper function (s)
#############################################################

#Used with qgg
run_prediction     = function(data_subset_updated, fixed_model, random_model, GRM_list, validate_list) {
  
X_formula          = switch(fixed_model,
                            X1 = "~ 1 + G + PC1 + PC2 + PC3",
                            X2 = "~ 1 + G + P + PC1 + PC2 + PC3", stop("Unsupported fixed_model"))

X_input            = model.matrix(as.formula(X_formula), data = data_subset_updated)
  
y                  = setNames(data_subset_updated$phenotype, rownames(data_subset_updated))

stopifnot(nrow(X_input) == length(y))
  
model              = tryCatch({ greml(y = y, X = X_input, GRM = GRM_list, validate = validate_list, ncores = cores) }, 
                     error = function(e) { cat("Error ", fixed_model, "/", random_model, ":", conditionMessage(e), "\n")
                     return(NULL) })
  
if (is.null(model)) return(NULL)
  
temp_output        = tryCatch({ model$accuracy$Corr %>% as.data.frame() %>% rownames_to_column("fold") %>%
                     mutate("fixed_model" = fixed_model, "random_model" = random_model) %>%rename(accuracy = ".") }, 

error = function(e) { cat("Error extracting accuracy for", fixed_model, "/", random_model, ":", conditionMessage(e), "\n")

return(NULL) })  

return(temp_output) }

#############################################################

#Used with MM4LMM
random_model_list= list("M1" = c("G"), "M2" = c("G", "P"))

fixed_model_list = list(X1 = "~ 1 + G + PC1 + PC2 + PC3",
                        X2 = "~ 1 + G + P + PC1 + PC2 + PC3")

kernel_list      = list("G" = G_GRM, "P" = NULL)
                        
create_z_mat     = function(input_data, model) {
  
Z_G              = diag(nrow(G_GRM))[match(input_data$id, rownames(G_GRM)), ,drop = FALSE]

Z_E              = diag(nrow(input_data))
  
ZL               = switch(model, M1 = list("G" = Z_G, E = Z_E), M2 = list("G" = Z_G, "P" = Z_G, "E" = Z_E), stop("Unknown model: ", model))
                      
              ZL }

#############################################################
#C) Validation- qgg (unpermuted)
#############################################################
  
final_unperm_out  = data.frame()

  for(current_trait in names(data_list)) {
  print(current_trait)

meta              = list("trait" = current_trait, "permuted" = "no", "permutation" = "0") 

data_subset       = data_list[[current_trait]] %>% dplyr::mutate(id = as.character(id)) %>% drop_na(phenotype, K.Cluster) %>% droplevels() 

validate_list     = split(seq_len(nrow(data_subset)), data_subset$genetic_cluster)  

G_GRM_ext         = G_GRM[data_subset$id, data_subset$id]
                    
M0                = list("G" = G_GRM_ext)        

data_subset_upd   = data_subset %>% dplyr::mutate(.row_order = row_number()) %>% left_join(loads %>% distinct(id, G), by = "id") %>% 
                    arrange(.row_order)

output            = bind_rows(run_prediction(data_subset_upd, "X1", "M0", M0, validate_list)) %>% mutate(!!!meta) %>%
                    dplyr::mutate("q_interval" = "baseline") 
                    
final_unperm_out  = rbind(final_unperm_out, output)
   
        for(current_interval in names(P_GRM_list)) {
   
          P_GRM   = P_GRM_list[[current_interval]]
          
loads_upd         = loads %>% dplyr::filter(q_interval == current_interval)

data_subset_upd   = data_subset %>% dplyr::mutate(.row_order = row_number()) %>% left_join(loads_upd, by = "id") %>% arrange(.row_order) 
                    
V_list            = list("G" = G_GRM[data_subset_upd$id, data_subset_upd$id], "P" = P_GRM[data_subset_upd$id, data_subset_upd$id])

output            = bind_rows(run_prediction(data_subset_upd, "X1", "M1", V_list, validate_list),
                              run_prediction(data_subset_upd, "X2", "M0", M0, validate_list)) %>% mutate(!!!meta) %>%
                    dplyr::mutate("q_interval" = current_interval) 
                                        
final_unperm_out  = rbind(final_unperm_out, output) }}
  
saveRDS(final_unperm_out, paste0(path_output, "validation_genetic_cluster_",submission,"_qgg.rds"))    
    
#############################################################
#D) Validation - MM4LMM (unpermuted)
#############################################################
             
final_unperm_out  = data.frame()

   for(current_interval in names(P_GRM_list)) {
   print(current_interval)
  
   loads_sub          = loads %>% dplyr::filter(q_interval == current_interval)
     
   kernel_list[["P"]] = P_GRM_list[[current_interval]]
     
       for(current_trait in names(data_list)) {
       
       meta              = list("trait" = current_trait, "permuted" = "no", "permutation" = "0") 
  
       data_subset       = data_list[[current_trait]] %>% 
                           dplyr::mutate(id = as.character(id)) %>% drop_na(phenotype, K.Cluster) %>% droplevels() %>% 
                           left_join(loads_sub, by = "id")
                           
          for(current_fold in unique(data_subset$genetic_cluster)) {
          
          data_train        = data_subset %>% dplyr::filter(genetic_cluster != current_fold) 
          data_test         = data_subset %>% dplyr::filter(genetic_cluster == current_fold) 
          
             for(current_fixed_model in names(fixed_model_list)) {
            
             formula           = as.formula(fixed_model_list[[current_fixed_model]])

             X_test            = model.matrix(formula, data = data_test)

               for(current_random_model in names(random_model_list)) { 
        
               Z_train         = create_z_mat(data_train, current_random_model)
         
               Z_test          = create_z_mat(data_test, current_random_model)
    
               V_train         = kernel_list[random_model_list[[current_random_model]]]
                    
               V_train[["E"]]  = diag(nrow(data_train))
            
               V_train         = V_train[names(Z_train)]
            
               y_observed      = data_test %>% dplyr::select(c("trait", "id", "phenotype"))  
         
               fixed_effects   = tryCatch(MMEst(Y = data_train$phenotype, Cofactor = data_train,
                                             formula = formula, ZList = Z_train, VarList = V_train, CritVar = 1e-5, NbCores = cores),
                                 error = function(e) { cat("MMEst error:", current_quantile, current_trait, conditionMessage(e), "\n")
                              
                                 NULL})
        
                              if(is.null(fixed_effects)) next
         
               random_effects  = tryCatch(MMBlup(Y = data_train$phenotype, Cofactor = data_train,
                                          fmla = formula, ZList = Z_train, VarList = V_train, ResMM = fixed_effects),
                                 error = function(e) { cat("MMBlup error:", current_quantile, current_trait, conditionMessage(e), "\n")
                              
                                 NULL})
            
                                if(is.null(random_effects)) next
          
               b               = as.vector(fixed_effects[["NullModel"]][["Beta"]])
               BLUEs           = as.vector(X_test %*% b)

               u_list          = random_effects[!names(random_effects) %in% c("E", "Error")]

               BLUPs           = foreach(i = seq_along(u_list), .combine = cbind) %do% { as.vector(Z_test[[i]] %*% u_list[[i]]) }

               BLUPs           = as.data.frame(BLUPs)
               names(BLUPs)    = paste0("BLUPs_", names(u_list))
            
        temp_output            = data.frame(id = data_test$id, observed = data_test$phenotype, predicted = BLUEs + rowSums(BLUPs)) %>% 
                                 dplyr::mutate("trait" = current_trait, "q_interval" = current_interval, 
                                               "random_model" = current_random_model, "fixed_model" = current_fixed_model, "fold" = current_fold)

        final_unperm_out       = rbind(final_unperm_out, temp_output) }}}}}

        saveRDS(final_unperm_out, paste0(path_output, "validation_genetic_cluster_",submission,"_MM4LMM.rds")) 

#############################################################
#E) Validation- qgg (permuted)
#############################################################

final_perm_out      = data.frame()

 for (P_GRM_perm_file in P_GRM_perm_files) {
 
 print(paste0("Reading: ", gsub("_", ":", sub("^GRMs_DA_permuted_", "", sub("\\.rds$", "", basename(P_GRM_perm_file))))))
 
 P_GRM_perm_chunk   = readRDS(P_GRM_perm_file)

   for(current_trait in names(data_list)) {
 
   data_subset      = data_list[[current_trait]] %>% dplyr::mutate(id = as.character(id)) %>% droplevels()

   validate_list    = split(seq_len(nrow(data_subset)), data_subset$genetic_cluster)  

   G_GRM_ext        = G_GRM[data_subset$id, data_subset$id]
                    
   M0               = list("G" = G_GRM_ext)
         
       for(current_permute in names(P_GRM_perm_chunk)) {
          
       P_GRM_perm   = P_GRM_perm_chunk[[current_permute]]
       

          for(current_interval in names(P_GRM_perm)) {
          
           loads_perm_upd  = loads_perm %>% 
                             dplyr::filter(permutation_seed == current_permute, q_interval == current_interval) %>% 
                             dplyr::select(c("id", "G", "P"))

           data_subset_upd = data_subset %>% 
                             dplyr::mutate(.row_order = row_number()) %>% left_join(loads_perm_upd, by = "id") %>% arrange(.row_order) 

           V_list          = list("G" = G_GRM_ext, "P" = P_GRM_perm[[current_interval]][data_subset$id, data_subset$id])
           
           output          = bind_rows(run_prediction(data_subset_upd, "X1", "M1", V_list, validate_list),
                                       run_prediction(data_subset_upd, "X2", "M0", M0, validate_list))  %>%
                             dplyr::mutate("trait" = current_trait, "permuted" = "yes", "permutation" = current_permute, 
                                           "q_interval" = current_interval) 
                    
          final_perm_out   = bind_rows(final_perm_out, output)  }}}
          
          rm(P_GRM_perm_chunk)
          
          gc() }
  
          saveRDS(final_perm_out, paste0(path_output, "validation_genetic_cluster_permuted_",submission,"_qgg.rds")) 
   
#############################################################