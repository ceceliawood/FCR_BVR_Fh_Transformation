# get Lasso coef CI

if (!require("pacman")) install.packages("pacman")
pacman::p_load(tidyverse, readxl, stringr, readr, glmnet, ISLR)


get_Lasso_coef_CI <- function(components, y, outer_pb = NULL) {
  
  sample_name <- grep("PDF", colnames(components), value = TRUE)
  colnames(components)[grepl("PDF", colnames(components))] <- "MechMix"
  x <- model.matrix(MechMix ~., components) 
  y <- y
  grid <- 10^seq(10, -2, length = 100)
  lasso.test <- glmnet(x, y, alpha = 1, lambda = grid, lower.limits = 0)
  
  cv.test <- cv.glmnet(x, y, alpha = 1, lower.limits = 0)
  bestlamtest <- cv.test$lambda.min
  
  lasso.pred <- predict(lasso.test, s = bestlamtest, newx = x)
  lasso.coef <- predict(lasso.test, type = "coefficients", s = bestlamtest)
  
  final_coefs <- as.data.frame(as.matrix(lasso.coef)) %>% 
    rownames_to_column(var = 'Name') %>%
    filter(!grepl('X', Name)) %>% 
    pivot_wider(names_from = 'Name', values_from = 's1') %>% 
    mutate(Sum = Fh + amSi + Gt + Lp + Kt + Br + Mt) %>% 
    mutate(across(Fh:Mt, ~ round(.x/Sum, digits = 4)))
  
  # bootstrap
  set.seed(42)
  n_boot <- 500
  n_coef <- 7
  coef_names <- colnames(final_coefs)[1:7]
  coef_matrix <- matrix(NA, nrow = n_boot, ncol = n_coef)
  colnames(coef_matrix) <- coef_names
  
  # inner progress bar for bootstrap iterations
  inner_pb <- progress_bar$new(
    format = paste0("  bootstrapping ", sample_name, " [:bar] :percent | ETA: :eta"),
    total = n_boot, clear = TRUE, width = 90
  )
  
  for (i in 1:n_boot) {
    inner_pb$tick()
    
    idx <- sample(1:nrow(x), replace = TRUE)
    fit_boot <- glmnet(x[idx, ], y[idx], alpha = 1, 
                       lambda = grid, lower.limits = 0)
    
    coefs <- as.vector(coef(fit_boot, s = bestlamtest))[-c(1, 2)]
    coef_sum <- sum(coefs)
    if (coef_sum > 0) {
      coef_matrix[i, ] <- round(coefs / coef_sum, digits = 4)
    } else {
      coef_matrix[i, ] <- 0
    }
  }
  
  # tick the outer file-level progress bar once bootstrap is done
  if (!is.null(outer_pb)) {
    outer_pb$tick(tokens = list(what = formatC(sample_name, width = 25, flag = "-")))
  }
  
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
    mutate(Sample = sample_name) %>% 
    select(-selection_rate)
  
  return(coef_summary)
}