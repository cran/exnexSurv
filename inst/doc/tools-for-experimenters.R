## ----include = FALSE----------------------------------------------------------
knitr::opts_chunk$set(
  collapse = TRUE,
  comment = "#>",
  fig.width = 7,
  fig.height = 5
)

## -----------------------------------------------------------------------------
library(exnexSurv)

set.seed(42)
d <- simulate_data(
  n = 20,
  beta = 0.5,
  sigma = 1.1,
  outlier_baskets = c(2, 8),
  resist_delta = -1.0,
  censoring_rate = 0.3,
  seed = 1
)

head(d)

## -----------------------------------------------------------------------------
attr(d, "true_theta")
attr(d, "true_beta")
attr(d, "true_sigma")

## -----------------------------------------------------------------------------
fit <- pooling_surv(
  Surv(time, event) ~ group + x1,
  data = d,
  iter = 1500,
  warmup = 750,
  chains = 2,
  keep_latent = TRUE,
  seed = 7,
  verbose = FALSE
)
print(fit)

## -----------------------------------------------------------------------------
curves <- survival_curves(fit)
head(curves)

## ----fig.show = "hold"--------------------------------------------------------
plot(curves)

## -----------------------------------------------------------------------------
nd <- data.frame(group = d$group[c(1, 21, 41)], x1 = c(0, 0.2, -0.1))
curves_nd <- survival_curves(fit, newdata = nd)
table(curves_nd$group)

## -----------------------------------------------------------------------------
median_survival(fit)

## -----------------------------------------------------------------------------
rmst(fit, tmax = 10)

## -----------------------------------------------------------------------------
w <- compute_waic(fit)
str(w[c("waic", "se_waic", "se_elpd_waic", "lpd", "p_waic", "elpd_waic")])

## -----------------------------------------------------------------------------
fit_group <- pooling_surv(
  Surv(time, event) ~ group,
  data = d,
  iter = 1500, warmup = 750, chains = 2, seed = 7, verbose = FALSE
)

compare_waic(without_covariate = fit_group, with_covariate = fit)

## -----------------------------------------------------------------------------
# Median survival (character labels or integer positions)
probability_superiority(fit, a = "1", b = "3", function_of = "median")

# Survival probability at t = 3
probability_superiority(fit, a = 1, b = 2, function_of = "survival", times = 3)

# RMST up to t = 10
probability_superiority(fit, a = 1, b = 2, function_of = "rmst", tmax = 10)

## -----------------------------------------------------------------------------
head(rank_probabilities(fit), 9)
exchangeability_probabilities(fit)

## ----fig.show = "hold"--------------------------------------------------------
posterior_predictive_check(fit, n_replicates = 50, seed = 1)
shrinkage_plot(fit)

