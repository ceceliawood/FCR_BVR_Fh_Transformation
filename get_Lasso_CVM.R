# Lasso Regression Mean Cross Validated Error (MSE)
# CEW
# 17 Dec 2025

pacman::p_load(tidyverse, readxl, stringr, readr, glmnet, ISLR)

get_Lasso_CVM <- function(components, y){
  
  # create data matrix
  colnames(components)[grepl("PDF", colnames(components))] <- "MechMix"
  #colnames(components)[8] <- "MechMix"
  x <- model.matrix(MechMix ~., components) 
  y <- y
  grid <- 10^seq(10, -2, length = 100)
  lasso.test <- glmnet(x, y, alpha = 1, lambda = grid, lower.limits = 0)
  
  # use cross validation to determine the best lambda
  cv.test <- cv.glmnet(x, y, alpha = 1, lower.limits = 0)
  
  cvm <- round(cv.test$cvm[cv.test$lambda == cv.test$lambda.min], digits = 4)
  cvsd <- round(cv.test$cvsd[cv.test$lambda == cv.test$lambda.min], digits = 4)
  
  #paste(cvm, '±', cvsd, sep = ' ')
  tibble(cvm, cvsd)
  
}
