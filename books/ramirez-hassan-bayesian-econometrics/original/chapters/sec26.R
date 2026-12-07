# ---- 2.6 A simple working example
# Load required package
library(metRology)

# ---- 2.6 A simple working example
# Input values
n <- 50                # Sample size
sample_mean <- 102     # Sample mean
sample_var <- 10       # Sample variance
alpha <- n - 1         # Degrees of freedom
se <- sqrt(sample_var / n)  # Standard error

# Confidence interval for the mean (95%)
lower_bound <- sample_mean - abs(qt(0.025, df = alpha)) * se
upper_bound <- sample_mean + abs(qt(0.025, df = alpha)) * se

cat(sprintf("95%% CI: [%.3f, %.3f]\n", lower_bound, upper_bound))

# ---- 2.6 A simple working example
# Probability that population mean is greater than y_cut
y_cut <- 103
prob_mu_gt_ycut <- 1 - pt.scaled(y_cut, df = alpha, mean = sample_mean, sd = se)

cat(sprintf("P(mu > %.1f) = %.4f\n", y_cut, prob_mu_gt_ycut))
