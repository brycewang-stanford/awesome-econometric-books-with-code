# ---- 2.4 The likelihood principle
# Binomial test: one-sided significance level for observing 9 or more successes in 12 trials

# Parameters
successes <- 9         # Number of observed successes
n_trials <- 12         # Total number of trials
p_null <- 0.5          # Null hypothesis success probability

# Calculate one-sided significance level
significance_level <- sum(dbinom(successes:n_trials, size = n_trials, prob = p_null))

# Output result with context
message(sprintf("One-sided significance level (P(X ≥ %d | H0: p = %.1f)): %.4f",                 successes, p_null, significance_level))

# ---- 2.4 The likelihood principle
# Negative binomial test: Probability of observing at least 3 tails before 9 heads (failures)

# Parameters
target_successes <- 3      # Number of target successes (e.g., tails)
num_failures <- 9          # Number of failures (e.g., heads)
p_success <- 0.5           # Probability of success (e.g., tails)

# Compute the one-sided significance level: P(X ≥ 3 successes before 9 failures)
significance_level <- 1 - pnbinom(q = num_failures - 1,
                                  size = target_successes,
                                  prob = p_success)

# Print result
message(sprintf("P(at least %d tails before %d heads): %.4f",
                target_successes, num_failures, significance_level))
