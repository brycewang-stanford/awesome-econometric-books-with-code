# ---- 13.8 Bayesian exponentially tilted empirical likelihood
rm(list = ls()); set.seed(10101)
library(betel2); library(ucminf)

# ---- 13.8 Bayesian exponentially tilted empirical likelihood
# Simulate data
N <- 2000; d <- 2; k <- 2
gamma <- 0.5; beta <- c(1, 1.2)
# Mixture
mum1 <- 1/2; mum2 <- -1/2
mu1 <- rnorm(N, mum1, 0.5); mu2 <- rnorm(N, mum2, 1.2)
mu <- sapply(1:N, function(i){sample(c(mu1[i], mu2[i]), 1, prob = c(0.5, 0.5))})
e <- rnorm(N)
z <- rnorm(N) # Instrument
xlat <- gamma*z + e # Unobserved regressor
nu <- rnorm(N) # Measurement error
x <- xlat + nu # Observed regressor
Xlat <- cbind(1, xlat)
y <- Xlat%*%beta + mu
dat <- data.frame(y = y, x = x, z = z) # Data
# BETEL using betel2
modiv <- betel2::make_etel_model(
  data = dat, 
  model = "iv", 
  formula = y ~ x, 
  wformula = NULL,
  mformula = ~ x,
  zformula = ~ z,
  vformula = ~ x)

theta0v <- betel2::etel_start_values(modiv,method = "linIV") 
thetamiv1 <- betel2::bayesetel(modiv, as.matrix(etel_get_data(modiv)), theta0v)

# ---- 13.8 Bayesian exponentially tilted empirical likelihood
n0 <- 1000 # burn-in
m <- 10000 # iterations beyond burn-in
MCMCexg <- MCMCpack::MCMCregress(y ~ x, burnin = n0, mcmc = m)
Data <- list(y = c(y), x = x, z = matrix(z, N, 1), w = matrix(rep(1, N), N, 1))
Mcmc <- list(R = m, nprint = 0)
MCMCivr <- bayesm::rivGibbs(Data, Mcmc = Mcmc)

# ---- 13.8 Bayesian exponentially tilted empirical likelihood
dfplot <- data.frame(betel = thetamiv1[,2], iv = MCMCivr[["betadraw"]], exo = MCMCexg[,2])
colnames(dfplot) <- c("betel", "iv", "exo")
library(tidyr)
library(dplyr)
library(ggplot2)

df_long <- dfplot |>
  pivot_longer(everything(), names_to = "Method", values_to = "Posterior") |>
  mutate(Method = factor(Method,
                         levels = c("betel","iv","exo"),
                         labels = c("betel","rivGibbs","MCMCregress")))

ggplot(df_long, aes(x = Posterior, color = Method, fill = Method)) +
  geom_density(alpha = 0.3, linewidth = 1) +
  geom_vline(xintercept = 1.2, linetype = "dashed", linewidth = 1, color = "black") +
  labs(
    title = "Posterior Densities with Population Value",
    x = expression(beta[1]),
    y = "Density"
  ) +
  theme_minimal(base_size = 14) +
  theme(
    legend.position = "top",
    legend.title = element_blank()
  )
