## ----setup, include = FALSE---------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>"
)

## ----eval = FALSE-------------------------------------------------------------
# pooling_surv(..., chains = 4, parallel_chains = FALSE)  # sequential (default)
# pooling_surv(..., chains = 4, parallel_chains = TRUE)   # concurrent

## ----eval = FALSE-------------------------------------------------------------
# library(exnexSurv)
# 
# fit <- pooling_surv(
#   Surv(time, event) ~ group + covariate_1,
#   data = trial_data,
#   iter = 3000, warmup = 1500,
#   chains = 4, parallel_chains = FALSE, seed = 42
# )

