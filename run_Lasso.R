# Run Lasso Regression Function

# CEW
# 17 Apr 2026

if (!require("pacman")) install.packages("pacman")
pacman::p_load('tidyverse', 'readr', 'glmnet', 'progress')
source('get_Lasso_CVM.R')
source('get_Lasso_coefs.R')
source('get_Lasso_coef_CI.R')

library(progress)

run_lasso <- function(data_dir, rLim1, rLim2, components) {
  
  files <- list.files(path = data_dir, full.names = TRUE)
  
  components <- components %>% 
    filter(r >= rLim1, r <= rLim2)
  
  final_df <- tibble()
  
  # outer progress bar — ticked inside get_Lasso_coef_CI when bootstrap finishes
  outer_pb <- progress_bar$new(
    format = "Completed: :what [:bar] :percent | Elapsed: :elapsed | ETA: :eta",
    total = length(files), clear = FALSE, width = 90
  )
  
  for (file in files) {
    nm <- tools::file_path_sans_ext(basename(file))
    
    new_data <- read_delim(file, show_col_types = FALSE, skip = 2) %>%
      filter(r >= rLim1, r <= rLim2) %>% 
      rename_with(~ nm, -r)
    
    Components_tmp <- full_join(components, new_data, by = "r") %>% 
      dplyr::select(!c(r))
    
    y <- Components_tmp[[nm]]
    
    raw_coefs <- get_Lasso_coefs(components = Components_tmp, y = y) %>%
      rownames_to_column(var = 'Name') %>%
      filter(!grepl('X', Name)) %>% 
      pivot_wider(names_from = 'Name', values_from = 's1') %>% 
      mutate(Sum = Fh + amSi + Gt + Lp + Kt + Br + Mt, Sample = nm) %>% 
      mutate(across(Fh:Mt, ~ round(.x/Sum, digits = 4))) 
    
    cvm <- get_Lasso_CVM(components = Components_tmp, y = y)
    
    # pass outer_pb into the helper function
    CI <- get_Lasso_coef_CI(components = Components_tmp, y = y, outer_pb = outer_pb) %>%
      mutate(
        MSE     = cvm$cvm,
        MSE_sd  = cvm$cvsd,
        RMSE    = sqrt(cvm$cvm)
      ) %>% 
      select(-c(MSE, MSE_sd))
    
    
    final_df <- final_df %>% rbind(CI)
  }
  
  return(final_df)
}