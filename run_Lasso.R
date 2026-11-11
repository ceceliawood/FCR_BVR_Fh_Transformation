# Run Lasso Regression Function

# CEW
# 17 Apr 2026

if (!require("pacman")) install.packages("pacman")
pacman::p_load('tidyverse', 'readr', 'glmnet', 'progress')
# source('get_Lasso_coefs.R')
# source('get_Lasso_coef_CI.R')

library(progress)

run_lasso <- function(data_dir, rLim1, rLim2, components,
                      block_size = NULL, predict = FALSE) {      # CHANGED
  
  files <- list.files(path = data_dir, full.names = TRUE)
  
  components <- components %>% 
    filter(r >= rLim1, r <= rLim2)
  
  final_df <- tibble()
  pred_all <- tibble()                                          # NEW
  
  
  for (file in files) {
    nm <- tools::file_path_sans_ext(basename(file))
    
    new_data <- read_delim(file, show_col_types = FALSE, skip = 2) %>%
      filter(r >= rLim1, r <= rLim2) %>% 
      rename_with(~ nm, -r)
    
    Components_tmp <- full_join(components, new_data, by = "r") %>% 
      arrange(r)                                                # NEW: blocks need r order
    r_vals <- Components_tmp$r                                  # NEW: keep r for predictions
    Components_tmp <- Components_tmp %>% 
      dplyr::select(!c(r))
    
    y <- Components_tmp[[nm]]
    
    raw_coefs1 <- get_Lasso_coefs(components = Components_tmp, y = y) %>%
      rownames_to_column(var = 'Name') %>%
      filter(!grepl('X', Name))
    
    names(raw_coefs1)[2] <- "s1"
    
    raw_coefs <- raw_coefs1 |> 
      pivot_wider(names_from = 'Name', values_from = 's1') %>% 
      mutate(Sum = Fh + amSi + Gt + Lp + Kt + Br, Sample = nm) %>% 
      mutate(across(Fh:Br, ~ round(.x/Sum, digits = 4))) 
    
    
    res <- get_Lasso_coef_CI(components = Components_tmp, y = y,
                             block_size = block_size,
                             predict = predict)                 # CHANGED
    
    if (predict) {                                              # NEW
      pred_all <- bind_rows(pred_all, mutate(res$pred, r = r_vals, .before = 1))
      res <- res$coefs
    }
    
    CI <- res %>%
      mutate(RMSE = sqrt(MSE)) %>%                              # CHANGED: MSE now from get_Lasso_coef_CI
      select(-c(MSE, MSE_sd))
    
    
    final_df <- final_df %>% rbind(CI)
  }
  
  if (predict) return(list(coefs = final_df, pred = pred_all))  # NEW
  return(final_df)
}