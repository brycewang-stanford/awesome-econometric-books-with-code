# ---- 7.3 Two Stage Least Squares
# Load required packages
library(dplyr)
library(haven)
library(AER) # for 2SLS

# Load the data
card <- read_dta("https://raw.github.com/scunning1975/mixtape/master/card.dta")

# 1. Wald IV as a ratio of two covariances
# Cov(Y,Z) = E[YZ] - E[Y]E[Z]
mean_wage <- mean(card$lwage, na.rm = TRUE)
mean_iv <- mean(card$nearc4, na.rm = TRUE)
mean_educ <- mean(card$educ, na.rm = TRUE)

yz_product <- mean_wage * mean_iv
sz_product <- mean_educ * mean_iv

mean_yz <- mean(card$lwage * card$nearc4, na.rm = TRUE)
mean_sz <- mean(card$educ * card$nearc4, na.rm = TRUE)

# Calculate covariances
cov_yz <- mean_yz - yz_product
cov_sz <- mean_sz - sz_product

# Wald IV estimator (ratio of covariances)
wald_iv1 <- cov_yz / cov_sz

# 2. Wald IV as a ratio of two OLS regression coefficients
# Reduced Form
rf_model <- fixest::feols(lwage ~ nearc4, data = card)
rf <- coef(rf_model)["nearc4"]

# First Stage
fs_model <- fixest::feols(educ ~ nearc4, data = card)
fs <- coef(fs_model)["nearc4"]

# Wald IV estimator (ratio of coefficients)
wald_iv2 <- rf / fs

# 3. Wald IV as Two-Stage Least Squares (manual)
# First stage
fs_model <- fixest::feols(educ ~ nearc4, data = card)
card$shat <- predict(fs_model)

# Second stage
ss_model <- fixest::feols(lwage ~ shat, data = card)
wald_2sls1 <- coef(ss_model)["shat"]

# 4. Wald IV using built-in 2SLS
iv_model <- ivreg(lwage ~ educ | nearc4, data = card)
wald_2sls2 <- coef(iv_model)["educ"]

# Display results
list(
  wald_iv1 = wald_iv1,
  wald_iv2 = wald_iv2,
  wald_2sls1 = wald_2sls1,
  wald_2sls2 = wald_2sls2
)

# ---- 7.6 College in the County Exercise
# Install and load required package
install.packages("ivDiag")
library(ivDiag)
library(haven)

# Read the Card data
card <- read_dta("https://raw.github.com/scunning1975/mixtape/master/card.dta")

# 1. Calculate the Olea-Pflueger effective F statistic
effF <- eff_F(data = card,
              Y = "lwage",
              D = "educ",
              Z = "nearc4",
              cl = NULL,  # No clustering
              weights = NULL)  # No weights

# 2. Perform Anderson-Rubin test with confidence intervals
ar_results <- AR_test(data = card,
                      Y = "lwage",
                      D = "educ",
                      Z = "nearc4",
                      controls = NULL,
                      CI = TRUE,  # Calculate confidence interval
                      alpha = 0.05)  # 5% significance level

# 3. For a complete analysis, you can use the omnibus function ivDiag
iv_results <- ivDiag(data = card,
                     Y = "lwage",
                     D = "educ",
                     Z = "nearc4",
                     bootstrap = TRUE,
                     run.AR = TRUE)

# View results
print(effF)  # Effective F statistic
print(ar_results)  # AR test results and confidence interval

# Plot the results
plot_coef(iv_results)

# ---- Judge Fixed Effects
library(tidyverse)
library(haven)
library(fixest)
library(SteinIV)

read_data <- function(df) {
  full_path <- paste(
    "https://raw.github.com/scunning1975/mixtape/master/",
    df,
    sep = ""
  )
  df <- read_dta(full_path)
  return(df)
}

judge <- read_data("judge_fe.dta")

#grouped variable names from the data set
judge_pre <- judge %>%
  select(starts_with("judge_")) %>%
  colnames() %>%
  subset(., . != "judge_pre_8") %>% # remove one for colinearity
  paste(., collapse = " + ")

demo <- judge %>%
  select(black, age, male, white) %>%
  colnames() %>%
  paste(., collapse = " + ")

off <- judge %>%
  select(fel, mis, sum, F1, F2, F3, M1, M2, M3, M) %>%
  colnames() %>%
  paste(., collapse = " + ")

prior <- judge %>%
  select(
    priorCases,
    priorWI5,
    prior_felChar,
    prior_guilt,
    onePrior,
    threePriors
  ) %>%
  colnames() %>%
  paste(., collapse = " + ")

control2 <- judge %>%
  mutate(bailDate = as.numeric(bailDate)) %>%
  select(day, day2, bailDate, t1, t2, t3, t4, t5) %>% # all but one time period for colinearity
  colnames() %>%
  paste(., collapse = " + ")

#formulas used in the OLS
min_formula <- as.formula(paste("guilt ~ jail3 + ", control2))
max_formula <- as.formula(paste(
  "guilt ~ jail3 + possess + robbery + DUI1st + drugSell + aggAss",
  demo,
  prior,
  off,
  control2,
  sep = " + "
))

#max variables and min variables
min_ols <- fixest::feols(min_formula, data = judge, vcov = "HC2")
max_ols <- fixest::feols(max_formula, data = judge, vcov = "HC2")

#--- Instrumental Variables Estimations
#-- 2sls main results
#- Min and Max Control formulas
min_formula <- as.formula(paste(
  "guilt ~ ",
  control2,
  " | 0 | jail3 ~ 0 +",
  judge_pre
))
max_formula <- as.formula(paste(
  "guilt ~",
  demo,
  "+ possess +",
  prior,
  "+ robbery +",
  off,
  "+ DUI1st +",
  control2,
  "+ drugSell + aggAss | 0 | jail3 ~ 0 +",
  judge_pre
))
#2sls for min and max
min_iv <- fixest::feols(min_formula, data = judge)
summary(min_iv)
max_iv <- fixest::feols(max_formula, data = judge)
summary(max_iv)


#-- JIVE main results
#- minimum controls
y <- judge %>%
  pull(guilt)

X_min <- judge %>%
  mutate(bailDate = as.numeric(bailDate)) %>%
  select(jail3, day, day2, t1, t2, t3, t4, t5, bailDate) %>%
  model.matrix(data = ., ~.)

Z_min <- judge %>%
  mutate(bailDate = as.numeric(bailDate)) %>%
  select(-judge_pre_8) %>%
  select(starts_with("judge_pre"), day, day2, t1, t2, t3, t4, t5, bailDate) %>%
  model.matrix(data = ., ~.)

jive.est(y = y, X = X_min, Z = Z_min)

#- maximum controls
X_max <- judge %>%
  mutate(bailDate = as.numeric(bailDate)) %>%
  select(
    jail3,
    white,
    age,
    male,
    black,
    possess,
    robbery,
    prior_guilt,
    prior_guilt,
    onePrior,
    priorWI5,
    prior_felChar,
    priorCases,
    DUI1st,
    drugSell,
    aggAss,
    fel,
    mis,
    sum,
    threePriors,
    F1,
    F2,
    F3,
    M,
    M1,
    M2,
    M3,
    day,
    day2,
    bailDate,
    t1,
    t2,
    t3,
    t4,
    t5
  ) %>%
  model.matrix(data = ., ~.)

Z_max <- judge %>%
  mutate(bailDate = as.numeric(bailDate)) %>%
  select(-judge_pre_8) %>%
  select(
    starts_with("judge_pre"),
    white,
    age,
    male,
    black,
    possess,
    robbery,
    prior_guilt,
    prior_guilt,
    onePrior,
    priorWI5,
    prior_felChar,
    priorCases,
    DUI1st,
    drugSell,
    aggAss,
    fel,
    mis,
    sum,
    threePriors,
    F1,
    F2,
    F3,
    M,
    M1,
    M2,
    M3,
    day,
    day2,
    bailDate,
    t1,
    t2,
    t3,
    t4,
    t5
  ) %>%
  model.matrix(data = ., ~.)

jive.est(y = y, X = X_max, Z = Z_max)

# ---- Elasticity of Demand
# Install and load required packages
install.packages("ivDiag")
install.packages("haven")
install.packages("AER")
install.packages("sandwich")
install.packages("lmtest")
library(ivDiag)
library(haven)
library(AER) # For instrumental variable regression
library(sandwich) # For robust standard errors
library(lmtest) # For hypothesis tests and robust SEs

# Read the Fulton Fish Market data
fulton <- read_dta(
  "https://github.com/scunning1975/mixtape/raw/master/Fulton.dta"
)

# Label variables for clarity
# q: Log quantity of whiting sold in pounds
# p: Log average daily price per pound
# Stormy: Instrument for p

# Convert day-of-week variables to factors
fulton$Mon <- as.factor(fulton$Mon)
fulton$Tue <- as.factor(fulton$Tue)
fulton$Wed <- as.factor(fulton$Wed)
fulton$Thu <- as.factor(fulton$Thu)

# OLS regression with robust standard errors
ols_model <- fixest::feols(q ~ p + Mon + Tue + Wed + Thu, data = fulton)
ols_robust <- coeftest(ols_model, vcov = vcovHC(ols_model, type = "HC1"))
cat("OLS Regression Results with Robust Standard Errors:\n")
print(ols_robust)

# 2SLS regression using 'Stormy' as an instrument for 'p'
iv_formula <- as.formula(
  "q ~ p + Mon + Tue + Wed + Thu | Stormy + Mon + Tue + Wed + Thu"
)
iv_model <- ivreg(iv_formula, data = fulton)
iv_robust <- coeftest(iv_model, vcov = vcovHC(iv_model, type = "HC1"))
cat("\n2SLS Regression Results with Robust Standard Errors:\n")
print(iv_robust)

# First-stage regression: p ~ Stormy + controls
first_stage <- fixest::feols(p ~ Stormy + Mon + Tue + Wed + Thu, data = fulton)
first_stage_robust <- coeftest(
  first_stage,
  vcov = vcovHC(first_stage, type = "HC1")
)
cat("\nFirst-Stage Regression Results:\n")
print(first_stage_robust)

# Calculate Olea-Pflueger effective F statistic
effF <- eff_F(
  data = fulton,
  Y = "q", # Dependent variable
  D = "p", # Endogenous variable
  Z = "Stormy", # Instrument
  cl = NULL, # No clustering
  weights = NULL
) # No weights
cat("\nOlea-Pflueger Effective F Statistic:\n")
print(effF)

# Perform Anderson-Rubin test with confidence intervals
ar_results <- AR_test(
  data = fulton,
  Y = "q",
  D = "p",
  Z = "Stormy",
  controls = c("Mon", "Tue", "Wed", "Thu"),
  CI = TRUE, # Confidence interval
  alpha = 0.05
) # 5% significance level
cat("\nAnderson-Rubin Test Results and Confidence Intervals:\n")
print(ar_results)

# Perform complete diagnostic analysis with ivDiag
iv_results <- ivDiag(
  data = fulton,
  Y = "q",
  D = "p",
  Z = "Stormy",
  controls = c("Mon", "Tue", "Wed", "Thu"),
  bootstrap = TRUE,
  run.AR = TRUE
)

# Print and plot the results
cat("\nIV Diagnostics Results:\n")
print(iv_results)
plot_coef(iv_results)
