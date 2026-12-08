# ---- Blocking
# Load necessary library
library(tidyverse)
library(broom)

# Set seed and generate data
set.seed(1000)
n <- 10000

# Create the data
data <- tibble(
  background = rnorm(n),
  pe = 1 + 1 * background + rnorm(n),
  income = 1 + 5 * pe + rnorm(n),
  college = 1 + 1 * background + 1 * pe + 1 * income + rnorm(n),
  earnings = 1 + 2 * college + 1 * income + rnorm(n)
)

# Treatment effect of college on earnings is 2

# Naive model is biased
naive_model <- fixest::feols(earnings ~ college, data = data)
summary(naive_model)

# Adjusted model controlling for income to satisfy the backdoor criterion
adjusted_model <- fixest::feols(earnings ~ college + income, data = data)
summary(adjusted_model)

# ---- Movie Stars and Controlling for Colliders
library(tidyverse)

set.seed(3444)

star_is_born <- tibble(
  beauty = rnorm(2500),
  talent = rnorm(2500),
  score = beauty + talent,
  c85 = quantile(score, .85),
  star = ifelse(score >= c85, 1, 0)
)

star_is_born %>%
  ggplot(aes(x = talent, y = beauty)) +
  geom_point(size = 0.5, shape = 23) +
  xlim(-4, 4) +
  ylim(-4, 4)

star_is_born %>%
  filter(star == 1) %>%
  ggplot(aes(x = talent, y = beauty)) +
  geom_point(size = 0.5, shape = 23) +
  xlim(-4, 4) +
  ylim(-4, 4)

star_is_born %>%
  filter(star == 0) %>%
  ggplot(aes(x = talent, y = beauty)) +
  geom_point(size = 0.5, shape = 23) +
  xlim(-4, 4) +
  ylim(-4, 4)

# ---- Discrimination and Collider Bias
# Load necessary libraries
library(tidyverse)

# Data-generating process (DGP)
set.seed(123)
tb <- tibble(
  female = ifelse(runif(10000) >= 0.5, 1, 0),
  ability = rnorm(10000),
  discrimination = female, # Discrimination linked to being female
  occupation = 1 + 2 * ability - 2 * discrimination + rnorm(10000),
  wage = 1 - discrimination + occupation + 2 * ability + rnorm(10000)
)

# Regressions
lm_1 <- fixest::feols(wage ~ female, tb) # Unconditional, biased
lm_2 <- fixest::feols(wage ~ female + occupation, tb) # Conditional, still biased
lm_3 <- fixest::feols(wage ~ female + occupation + ability, tb) # Fully conditional, unbiased

# Display regression results
fixest::etable(
  lm_1,
  lm_2,
  lm_3,
  headers = c(
    "Unconditional (Biased)",
    "Conditional (Biased)",
    "Fully Conditional (Unbiased)"
  )
)
