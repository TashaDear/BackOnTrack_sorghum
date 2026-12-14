#############################################################
library("dplyr")
library("readr")
library("SNPRelate")
library("tidyverse")
library("fastdfe")
library("data.table")
library("foreach")
library("reticulate")
library("ggridges")
library("doParallel")

registerDoParallel(cores= detectCores() - 1)
fd  = load_fastdfe() 
np  = import("numpy")
#############################################################
#A) Paths
#############################################################

submission              = "submission2"

path                    = "/home/tasha/backontrack/"
path_input              = paste0(path, "input/prepared_data/")
path_output             = paste0(path, "output/SFS/")

#############################################################
#B) Load input
#############################################################

SFS_input_list          = readRDS(paste0(path_input, "SFS_input_", submission, ".rds"))
                                 
#############################################################
#C) Initilize functions (FastDFE)
#############################################################

BaseInference            = fd$BaseInference
JointInference           = fd$JointInference
Spectra                  = fd$Spectra
Spectrum                 = fd$Spectrum
shared_params            = fd$SharedParams
Param                    = fd$Parametrization
subclass_names           = sapply(reticulate::py_get_attr(Param, "__subclasses__")(), function(cls) reticulate::py_get_attr(cls, "__name__"))

gamma_exp_class          = reticulate::py_get_attr(fd, "GammaExpParametrization")
gamma_exp_instance       = gamma_exp_class()

gamma_dis_class          = reticulate::py_get_attr(fd, "DisplacedGammaParametrization")
gamma_dis_instance       = gamma_dis_class()

input_coefficients       = seq(-100, 100, length.out = 1000) 

#############################################################
#D) Marginal SFS function
#############################################################

run_SFS                  = function(input, ver, filtered) {

SFS_parameters_final     = data.frame()
SFS_spectra_final        = data.frame()
DFE_discrete_final       = data.frame()

max_p_b                  = 1 
max_S_b                  = 100 

for(current_range in names(input)) {
print(paste0("category: ", current_range))

#Project the full-sample spectra to n = 20 (hypergeometric sampling of 20 haplotypes)
sfs_neutral              = fd$Spectrum(as.numeric(unlist(input[[current_range]][["neu"]])))$subsample(20L)
sfs_selected             = fd$Spectrum(as.numeric(unlist(input[[current_range]][["sel"]])))$subsample(20L)
  
Marginal                 = BaseInference(sfs_neut = sfs_neutral,
                                         sfs_sel  = sfs_selected,
                                         n_runs   = 100, 
                                         do_bootstrap = TRUE,
                                         bounds   = list(p_b = c(0, max_p_b), S_b = c(0.0001, max_S_b)))  
                                         
sfs_output               = BaseInference$run(Marginal)

SFS_param                = Marginal$params_mle %>% as.data.frame() %>% 
                           dplyr::mutate("analysis"   = "Marginal", 
                                         "esm_interval" = current_range, 
                                         "alpha"      = Marginal$alpha,
                                         "theta"      = Marginal$theta, 
                                         "llik"       = Marginal$likelihood) 

SFS_spectra              = data.frame("analysis"      = "Marginal",
                                      "esm_interval"  = current_range,
                                      "bin"           = factor(seq_along(Marginal$sfs_mle$polymorphic)),                
                                      "predicted_sel" = Marginal$sfs_mle$polymorphic,
                                      "observed_neu"  = Marginal$sfs_neut$polymorphic, 
                                      "observed_sel"  = Marginal$sfs_sel$polymorphic)
                                                                        
disc                     = BaseInference$get_discretized(Marginal)

DFE_discrete             = data.frame(analysis     = "Marginal",
                                      esm_interval = current_range,
                                      proportion   = disc[[1]],
                                      UC           = disc[[2]][2, ], 
                                      LC           = disc[[2]][1, ],
                                      interval     = cut(c(-Inf, -100, -10, -1, 0, 1, Inf)[-1], 
                                                     breaks = c(-Inf, -100, -10, -1, 0, 1, Inf), include.lowest = TRUE))      
                                                                                                       
SFS_parameters_final     = rbind(SFS_param, SFS_parameters_final)
SFS_spectra_final        = rbind(SFS_spectra, SFS_spectra_final)
DFE_discrete_final       = rbind(DFE_discrete, DFE_discrete_final) }

SFS_DFE_marginal         = list("SFS_param"   = SFS_parameters_final, 
                                "SFS_spectra" = SFS_spectra_final, 
                                "DFE_dis"     = DFE_discrete_final)  

saveRDS(SFS_DFE_marginal, paste0(path_output, "SFS_marginal_", ver,"_",filtered,"_",submission,".rds")) }
  
############################################################# 
#E) Run functions
############################################################# 

run_SFS(SFS_input_list[["filtered_v1"]], "v1", "filtered")
run_SFS(SFS_input_list[["filtered_v2"]], "v2", "filtered") 
run_SFS(SFS_input_list[["unfiltered_v1"]], "v1", "unfiltered")
run_SFS(SFS_input_list[["unfiltered_v2"]], "v2", "unfiltered")        

############################################################# 
#############################################################
