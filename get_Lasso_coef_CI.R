# get Lasso coef CI

if (!require("pacman")) install.packages("pacman")
pacman::p_load(tidyverse, readxl, stringr, readr, glmnet, ISLR)


get_Lasso_coef_CI <- function(components, y, block_size = NULL, predict = FALSE) {
  
  sample_name <- grep("PDF", colnames(components), value = TRUE)
  colnames(components)[grepl("PDF", colnames(components))] <- "MechMix"
  
  # NEW: component names come from the data, not hard-coded
  comp_names <- setdiff(colnames(components), "MechMix")
  
  x <- model.matrix(MechMix ~., components) 
  y <- y
  grid <- 10^seq(10, -2, length = 100)
  lasso.test <- glmnet(x, y, alpha = 1, lambda = grid, lower.limits = 0)
  
  cv.test <- cv.glmnet(x, y, alpha = 1, lower.limits = 0)
  bestlamtest <- cv.test$lambda.min
  
  cvm  <- round(cv.test$cvm[cv.test$lambda == bestlamtest],  digits = 4)
  cvsd <- round(cv.test$cvsd[cv.test$lambda == bestlamtest], digits = 4)
  
  lasso.pred <- predict(lasso.test, s = bestlamtest, newx = x)
  lasso.coef <- predict(lasso.test, type = "coefficients", s = bestlamtest)
  
  final_coefs1 <- as.data.frame(as.matrix(lasso.coef)) %>% 
    rownames_to_column(var = 'Name') %>%
    filter(Name %in% comp_names)          # CHANGED: keep only component rows
  
  names(final_coefs1)[2] <- "s1"
  
  final_coefs <- final_coefs1 |> 
    pivot_wider(names_from = 'Name', values_from = 's1') %>% 
    mutate(Sum = rowSums(across(all_of(comp_names)))) %>%              
    mutate(across(all_of(comp_names), ~ round(.x/Sum, digits = 4)))    
  
  # bootstrap
  set.seed(42)
  n_boot <- 500
  n_coef <- length(comp_names)            
  coef_names <- comp_names                
  coef_matrix <- matrix(NA, nrow = n_boot, ncol = n_coef)
  colnames(coef_matrix) <- coef_names
  n_obs <- nrow(x)
  if (is.null(block_size)) block_size <- ceiling(n_obs^(1/3))   # rule-of-thumb default
  block_size <- min(block_size, n_obs)
  n_blocks   <- ceiling(n_obs / block_size)
  block_starts <- 1:(n_obs - block_size + 1)
  
  
  for (i in 1:n_boot) {
    
    starts <- sample(block_starts, n_blocks, replace = TRUE)
    idx <- unlist(lapply(starts, function(s) s:(s + block_size - 1)))[1:n_obs]
    fit_boot <- glmnet(x[idx, ], y[idx], alpha = 1, 
                       lambda = grid, lower.limits = 0)
    
    # CHANGED: pull coefficients by name instead of dropping positions 1:2
    coefs <- as.vector(coef(fit_boot, s = bestlamtest)[comp_names, 1])
    coef_sum <- sum(coefs)
    if (coef_sum > 0) {
      coef_matrix[i, ] <- round(coefs / coef_sum, digits = 4)
    } else {
      coef_matrix[i, ] <- 0
    }
  }
  
  # tick the outer file-level progress bar once bootstrap is done
  
  
  coef_summary <- data.frame(
    ID             = colnames(coef_matrix),
    mean           = apply(coef_matrix, 2, mean),
    lower          = apply(coef_matrix, 2, quantile, 0.025),
    upper          = apply(coef_matrix, 2, quantile, 0.975),
    selection_rate = apply(coef_matrix, 2, function(x) mean(x > 0))
  )
  
  coef_summary <- coef_summary[order(coef_summary$mean), ]
  coef_summary$ID <- factor(coef_summary$ID, levels = coef_summary$ID)
  rownames(coef_summary) <- NULL
  
  coef_summary <- coef_summary %>%
    mutate(Sample = sample_name,
           MSE    = cvm,          
           MSE_sd = cvsd) %>%
    select(-selection_rate)
  
  if (predict) {
    pred_df <- tibble(
      Sample    = sample_name,
      observed  = as.vector(y),
      predicted = as.vector(lasso.pred),
      residual  = observed - predicted
    )
    return(list(coefs = coef_summary, pred = pred_df))
  }
  
  return(coef_summary)
}