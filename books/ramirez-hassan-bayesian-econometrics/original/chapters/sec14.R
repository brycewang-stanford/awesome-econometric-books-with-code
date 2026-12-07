# ---- 1.3 Bayesian reports: Decision theory under uncertainty
########################## Decision theory ########################## 

# Load required package
library(HDInterval)

# Posterior parameters
posterior_shape <- sum(y) + a0_eb
posterior_scale <- b0_eb / (n_obs * b0_eb + 1)

# Posterior draws
n_draws <- 1e6
posterior_draws <- rgamma(n_draws, shape = posterior_shape, scale = posterior_scale)

# Optimal point estimates
mean_quad_loss <- posterior_shape * posterior_scale
median_abs_loss <- qgamma(0.5, shape = posterior_shape, scale = posterior_scale)

# Generalized absolute loss with asymmetric costs
k0 <- 2
k1 <- 1
quantile_weight <- k0 / (k0 + k1)
generalized_abs_loss <- quantile(posterior_draws, probs = quantile_weight)

# Display point estimates
message(sprintf("Quadratic loss (mean): %.4f", mean_quad_loss))

# ---- 1.3 Bayesian reports: Decision theory under uncertainty
message(sprintf("Absolute loss (median): %.4f", median_abs_loss))

# ---- 1.3 Bayesian reports: Decision theory under uncertainty
message(sprintf("Generalized absolute loss (quantile %.2f): %.4f", quantile_weight, generalized_abs_loss))

# ---- 1.3 Bayesian reports: Decision theory under uncertainty
# Hypothesis test: H0: λ ∈ [0, 1), H1: λ ≥ 1
k0 <- 1
k1 <- 1
prob_h0 <- pgamma(1, shape = posterior_shape, scale = posterior_scale)
prob_h1 <- 1 - prob_h0
decision_threshold <- k1 / (k0 + k1)

message(sprintf("P(H0: λ < 1): %.4f", prob_h0))

# ---- 1.3 Bayesian reports: Decision theory under uncertainty
message(sprintf("P(H1: λ ≥ 1): %.4f", prob_h1))

# ---- 1.3 Bayesian reports: Decision theory under uncertainty
message(sprintf("Reject H0? %s", ifelse(prob_h1 > decision_threshold, "Yes", "No")))

# ---- 1.3 Bayesian reports: Decision theory under uncertainty
# Credible intervals
ci_lower <- qgamma(0.025, shape = posterior_shape, scale = posterior_scale)
ci_upper <- qgamma(0.975, shape = posterior_shape, scale = posterior_scale)
hdi_interval <- HDInterval::hdi(posterior_draws, credMass = 0.95)

message(sprintf("95%% Credible Interval (Quantiles): [%.4f, %.4f]", ci_lower, ci_upper))

# ---- 1.3 Bayesian reports: Decision theory under uncertainty
message(sprintf("95%% HDI: [%.4f, %.4f]", hdi_interval[1], hdi_interval[2]))

# ---- 1.3 Bayesian reports: Decision theory under uncertainty
# Optimal prediction under quadratic loss
nbinom_p <- posterior_scale / (posterior_scale + 1)
opt_predictive <- (nbinom_p / (1 - nbinom_p)) * posterior_shape
message(sprintf("Optimal predictive (quadratic loss): %.4f", opt_predictive))
