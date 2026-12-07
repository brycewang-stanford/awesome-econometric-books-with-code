# ---- 4.1.1 Gibbs sampler
# Clean workspace and set seed
rm(list = ls())
set.seed(10101)

# Load data
dataset <- read.csv(
  "https://raw.githubusercontent.com/besmarter/BSTApp/refs/heads/master/DataApp/MiningDataCarlin.csv",
  header = TRUE
)

str(dataset)

# ---- 4.1.1 Gibbs sampler
# Hyperparameters
a10 <- 0.5; b10 <- 1
a20 <- 0.5; b20 <- 1

# Extract data
y <- dataset$Count
sum_y <- sum(y)
N <- length(y)

# Storage for posterior samples
S <- 10000
theta1 <- numeric(S)
theta2 <- numeric(S)
kk <- numeric(S)

# Initial value of change point
k <- 60

# Gibbs sampler
for (i in 1:S) {
  a1 <- a10 + sum(y[1:k])
  b1 <- b10 + k
  theta1[i] <- rgamma(1, shape = a1, rate = b1)
  
  a2 <- a20 + sum(y[(k + 1):N])
  b2 <- b20 + (N - k)
  theta2[i] <- rgamma(1, shape = a2, rate = b2)
  
  pp <- numeric(N)
  for (l in 1:N) {
    pp[l] <- exp(l * (theta2[i] - theta1[i])) *
      (theta1[i] / theta2[i])^sum(y[1:l])
  }
  
  prob <- pp / sum(pp)
  k <- sample(1:N, 1, prob = prob)
  kk[i] <- k
}

# Summaries
library(coda)
summary(mcmc(theta1))

# ---- 4.1.1 Gibbs sampler
summary(mcmc(theta2))

# ---- 4.1.1 Gibbs sampler
summary(mcmc(kk))

# ---- 4.1.1 Gibbs sampler
# Plot histogram
hist(
  kk,
  main = "Histogram: Posterior mean change point",
  xlab = "Posterior mean",
  col = "blue",
  breaks = 25
)

# ---- 4.1.2 Metropolis-Hastings
# Clear workspace and set seed for reproducibility
rm(list = ls())
set.seed(10101)

# Beta distribution parameters
a_n <- 16.55
b_n <- 39.57

# Number of samples
S <- 100000

# Initialize vectors
samples <- numeric(S)
accept_flags <- logical(S)

# Initial value
samples[1] <- runif(1)

# Metropolis-Hastings sampling
for (s in 2:S) {
  candidate <- runif(1)
  
  alpha <- dbeta(candidate, a_n, b_n) / dbeta(samples[s - 1], a_n, b_n)
  u <- runif(1)
  
  if (u <= alpha) {
    samples[s] <- candidate
    accept_flags[s] <- TRUE
  } else {
    samples[s] <- samples[s - 1]
    accept_flags[s] <- FALSE
  }
}

# Posterior summaries
mean_accept <- mean(accept_flags)
mean_sample <- mean(samples)
sd_sample <- sd(samples)

# True mean and standard deviation of Beta(a_n, b_n)
true_mean <- a_n / (a_n + b_n)
true_sd <- sqrt((a_n * b_n) / ((a_n + b_n)^2 * (a_n + b_n + 1)))

# Print summaries
cat("Acceptance rate:", mean_accept, "\n")

# ---- 4.1.2 Metropolis-Hastings
cat("Sample mean:", mean_sample, " | True mean:", true_mean, "\n")

# ---- 4.1.2 Metropolis-Hastings
cat("Sample SD:  ", sd_sample, " | True SD:  ", true_sd, "\n")

# ---- 4.1.2 Metropolis-Hastings
# Histogram and overlaid density
hist_info <- hist(
  samples,
  breaks = 50,
  col = "blue",
  xlab = "Proportion of Ph.D. students sleeping ≥ 6 hours",
  main = "Beta draws from a Metropolis-Hastings algorithm"
)

x_vals <- seq(min(samples), max(samples), length.out = 50)
y_vals <- dbeta(x_vals, a_n, b_n)
y_vals <- y_vals * diff(hist_info$mids[1:2]) * length(samples)

lines(x_vals, y_vals, col = "red", lwd = 2)

# ---- 4.1.3 Hamiltonian Monte Carlo
# Load packages
library(MASS)
library(mvtnorm)

# ---- 4.1.3 Hamiltonian Monte Carlo
library(coda)
library(ggplot2)
library(ggpubr)
library(latex2exp)

set.seed(10101)

###----------------------------------------------
### Functions
###----------------------------------------------

# Gibbs sampler
gibbs_sampler <- function(theta, rho) {
  rnorm(1, mean = rho * theta, sd = sqrt(1 - rho^2))
}

# Metropolis-Hastings sampler
mh_sampler <- function(theta, rho, sig2) {
  sigma_target <- matrix(c(1, rho, rho, 1), 2, 2)
  sigma_proposal <- matrix(c(1, sig2, sig2, 1), 2, 2)
  
  theta_candidate <- mvrnorm(1, mu = theta, Sigma = sigma_proposal)
  
  a <- dmvnorm(theta_candidate, mean = c(0, 0), sigma = sigma_target) /
    dmvnorm(theta, mean = c(0, 0), sigma = sigma_target)
  
  if (runif(1) <= a) {
    list(theta = theta_candidate, accept = 1)
  } else {
    list(theta = theta, accept = 0)
  }
}

# Hamiltonian Monte Carlo
hmc_sampler <- function(theta, rho, epsilon, M) {
  sigma_target <- matrix(c(1, rho, rho, 1), 2, 2)
  L <- ceiling(1 / epsilon)
  M_inv <- solve(M)
  K <- length(theta)
  
  # Initial momentum
  momentum <- t(rmvnorm(1, mean = rep(0, K), sigma = M))
  theta_old <- theta
  
  # Initial log posterior + kinetic energy
  log_start <- dmvnorm(theta_old, mean = rep(0, K), sigma = sigma_target, log = TRUE) +
    dmvnorm(as.vector(momentum), mean = rep(0, K), sigma = M, log = TRUE)
  
  # Leapfrog steps
  for (l in 1:L) {
    grad <- -solve(sigma_target) %*% theta
    if (l == 1 || l == L) {
      momentum <- momentum + 0.5 * epsilon * grad
    } else {
      momentum <- momentum + epsilon * grad
    }
    theta <- theta + epsilon * M_inv %*% momentum
  }
  
  # Final log posterior + kinetic energy
  log_end <- dmvnorm(as.vector(theta), mean = rep(0, K), sigma = sigma_target, log = TRUE) +
    dmvnorm(as.vector(momentum), mean = rep(0, K), sigma = M, log = TRUE)
  
  alpha <- min(1, exp(log_end - log_start))
  
  if (runif(1) <= alpha) {
    theta_new <- as.vector(theta)
  } else {
    theta_new <- theta_old
  }
  
  list(theta = theta_new, prob = alpha)
}

###----------------------------------------------
### Parameters and storage
###----------------------------------------------

rho <- 0.98
sig2 <- 0.18^2
S_gibbs <- 8000
thin <- 20
K <- 2
keep <- seq(0, S_gibbs, by = thin)[-1]

theta_post_gibbs <- matrix(NA, S_gibbs, K)
theta_post_mh <- matrix(NA, S_gibbs, K)
accept_mh <- logical(S_gibbs)

theta_gibbs <- c(-2, 3)
theta_mh <- c(-2, 3)

###----------------------------------------------
### Gibbs and Metropolis-Hastings
###----------------------------------------------

for (s in 1:S_gibbs) {
  theta1 <- gibbs_sampler(theta_gibbs[2], rho)
  theta2 <- gibbs_sampler(theta1, rho)
  theta_gibbs <- c(theta1, theta2)
  
  res_mh <- mh_sampler(theta_mh, rho, sig2)
  theta_mh <- res_mh$theta
  
  theta_post_gibbs[s, ] <- theta_gibbs
  theta_post_mh[s, ] <- theta_mh
  accept_mh[s] <- res_mh$accept
}

cat("MH acceptance rate:", mean(accept_mh[keep]), "\n")

# ---- 4.1.3 Hamiltonian Monte Carlo
mcmc_gibbs <- mcmc(theta_post_gibbs[keep, ])
mcmc_mh <- mcmc(theta_post_mh[keep, ])

summary(mcmc_gibbs)

# ---- 4.1.3 Hamiltonian Monte Carlo
autocorr.plot(mcmc_gibbs)

# ---- 4.1.3 Hamiltonian Monte Carlo
plot(mcmc_mh)

# ---- 4.1.3 Hamiltonian Monte Carlo
autocorr.plot(mcmc_mh)

# ---- 4.1.3 Hamiltonian Monte Carlo
###----------------------------------------------
### Hamiltonian Monte Carlo
###----------------------------------------------

S_hmc <- 400
epsilon <- 0.05
M <- diag(2)

theta_post_hmc <- matrix(NA, S_hmc, K)
accept_prob_hmc <- numeric(S_hmc)
theta_hmc <- c(-2, 3)

for (s in 1:S_hmc) {
  res_hmc <- hmc_sampler(theta_hmc, rho, epsilon, M)
  theta_hmc <- res_hmc$theta
  theta_post_hmc[s, ] <- theta_hmc
  accept_prob_hmc[s] <- res_hmc$prob
}

mcmc_hmc <- mcmc(theta_post_hmc)
summary(mcmc_hmc)

# ---- 4.1.3 Hamiltonian Monte Carlo
summary(accept_prob_hmc)

# ---- 4.1.3 Hamiltonian Monte Carlo
plot(mcmc_hmc)

# ---- 4.1.3 Hamiltonian Monte Carlo
autocorr.plot(mcmc_hmc)

# ---- 4.1.3 Hamiltonian Monte Carlo
###----------------------------------------------
### Comparison Plot
###----------------------------------------------

df_plot <- data.frame(
  Iter = 1:S_hmc,
  HMC = theta_post_hmc[, 1],
  MH = theta_post_mh[keep, 1],
  Gibbs = theta_post_gibbs[keep, 1]
)

g1 <- ggplot(df_plot, aes(x = Iter)) +
  geom_point(aes(y = HMC), color = "black") +
  labs(x = "Iteration", y = TeX("$\\theta_{1}$"), title = "HMC algorithm")

g2 <- ggplot(df_plot, aes(x = Iter)) +
  geom_point(aes(y = MH), color = "black") +
  labs(x = "Iteration", y = TeX("$\\theta_{1}$"), title = "M-H algorithm")

g3 <- ggplot(df_plot, aes(x = Iter)) +
  geom_point(aes(y = Gibbs), color = "black") +
  labs(x = "Iteration", y = TeX("$\\theta_{1}$"), title = "Gibbs sampling")

ggarrange(g3, g2, g1, labels = c("A", "B", "C"), ncol = 3)
