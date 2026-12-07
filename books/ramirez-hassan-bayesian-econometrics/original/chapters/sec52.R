# ---- 4.2 Importance sampling
# Load required libraries
library(ggplot2)
library(ggpubr)
library(dplyr)

set.seed(10101)

# Parameters
S <- 20000  # Proposal sample size
L <- 10000  # Posterior sample size

###----------------------------------
### Importance Sampling: Normal proposal
###----------------------------------
theta_norm <- rnorm(S)
weights_norm <- dcauchy(theta_norm) / dnorm(theta_norm)
weights_norm <- weights_norm / sum(weights_norm)

theta_cauchy_norm <- sample(theta_norm, size = L, replace = TRUE, prob = weights_norm)
df_norm <- data.frame(x = theta_cauchy_norm)

g1 <- ggplot(df_norm, aes(x = x)) +
  geom_histogram(aes(y = after_stat(density)), bins = 50,
                 fill = "skyblue", color = "black") +
  stat_function(fun = dcauchy, color = "red", linewidth = 1.2) +
  labs(title = "Cauchy draws via Importance Sampling",
       subtitle = "Normal(0,1) proposal",
       x = "x", y = "Density") +
  theme_minimal()

###----------------------------------
### Importance Sampling: Student's t proposal
###----------------------------------
df_t <- 3
theta_t <- rt(S, df = df_t)
weights_t <- dcauchy(theta_t) / dt(theta_t, df = df_t)
weights_t <- weights_t / sum(weights_t)

theta_cauchy_t <- sample(theta_t, size = L, replace = TRUE, prob = weights_t)
df_tpost <- data.frame(x = theta_cauchy_t)

g2 <- ggplot(df_tpost, aes(x = x)) +
  geom_histogram(aes(y = after_stat(density)), bins = 50,
                 fill = "lightgreen", color = "black") +
  stat_function(fun = dcauchy, color = "red", linewidth = 1.2) +
  labs(title = "Cauchy draws via Importance Sampling",
       subtitle = "Student's t (df = 3) proposal",
       x = "x", y = "Density") +
  theme_minimal()

###----------------------------------
### Plot Importance Weights
###----------------------------------
df_weights <- data.frame(
  index = 1:S,
  Normal = weights_norm,
  Student_t = weights_t
)

g3 <- ggplot(df_weights) +
  geom_point(aes(x = index, y = Normal), color = "black", alpha = 0.6, size = 0.7) +
  geom_point(aes(x = index, y = Student_t), color = "blue", alpha = 0.6, size = 0.7) +
  labs(title = "Importance Sampling Weights",
       x = "Index", y = "Weight") +
  scale_y_continuous(trans = "log1p") +
  theme_minimal()

###----------------------------------
### Arrange and display plots
###----------------------------------
ggarrange(g1, g2, g3, ncol = 1, labels = c("A", "B", "C"))
