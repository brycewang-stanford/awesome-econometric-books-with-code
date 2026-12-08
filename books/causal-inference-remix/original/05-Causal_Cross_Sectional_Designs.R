# ---- Titanic Example
library(tidyverse)
library(haven)
library(broom) # For tidying model outputs

read_data <- function(df) {
  full_path <- paste(
    "https://raw.github.com/scunning1975/mixtape/master/",
    df,
    sep = ""
  )
  df <- read_dta(full_path)
  return(df)
}

titanic <- read_data("titanic.dta") %>%
  mutate(d = if_else(class == 1, 1, 0))

ey1 <- titanic %>%
  filter(d == 1) %>%
  pull(survived) %>%
  mean()

ey0 <- titanic %>%
  filter(d == 0) %>%
  pull(survived) %>%
  mean()

sdo <- ey1 - ey0

# Run a regression of survived onto d
regression_result <- fixest::feols(survived ~ d, data = titanic)
tidy(regression_result)

# Generate dummies for the stratified variables according to the s variable
titanic <- titanic %>%
  mutate(
    female = as.numeric(sex == 0),
    male = as.numeric(sex == 1),
    s = case_when(
      female == 1 & age == 1 ~ 1, # adult female
      female == 1 & age == 0 ~ 2, # child female
      female == 0 & age == 1 ~ 3, # adult male
      female == 0 & age == 0 ~ 4 # child male
    ),
    s1 = as.numeric(s == 1),
    s2 = as.numeric(s == 2),
    s3 = as.numeric(s == 3),
    s4 = as.numeric(s == 4)
  )

# Summarize counts and means by treatment status (d)
summary_by_d <- titanic %>%
  group_by(d) %>%
  summarize(
    count_s1 = sum(s1),
    mean_s1 = mean(s1),
    count_s2 = sum(s2),
    mean_s2 = mean(s2),
    count_s3 = sum(s3),
    mean_s3 = mean(s3),
    count_s4 = sum(s4),
    mean_s4 = mean(s4),
    .groups = 'drop'
  )

print(summary_by_d)

# ---- Titanic Example
# Load necessary libraries
library(dplyr)
library(haven)

# Load Titanic dataset
titanic <- read_dta("https://github.com/scunning1975/mixtape/raw/master/titanic.dta") %>%
  mutate(
    d = ifelse(class == 1, 1, 0),  # Treatment indicator
    s = case_when(  # Stratify by sex and age
      sex == 0 & age == 1 ~ 1,  # Adult female
      sex == 0 & age == 0 ~ 2,  # Child female
      sex == 1 & age == 1 ~ 3,  # Adult male
      sex == 1 & age == 0 ~ 4,  # Child male
      TRUE ~ 0
    )
  )

# Step 1: Calculate differences in mean survival rates for each stratum
calculate_differences <- function(data, strata) {
  data %>%
    filter(s == strata) %>%
    summarize(
      ey11 = mean(survived[d == 1], na.rm = TRUE),  # Treated
      ey10 = mean(survived[d == 0], na.rm = TRUE),  # Control
      diff = ey11 - ey10  # Difference
    ) %>%
    mutate(stratum = strata)
}

differences <- bind_rows(lapply(1:4, function(i) calculate_differences(titanic, i)))

# Step 2: Calculate total observations for ATE, ATT, and ATU
n_total <- nrow(titanic)
n_treated <- nrow(titanic %>% filter(d == 1))
n_control <- nrow(titanic %>% filter(d == 0))

# Calculate stratum-specific counts
stratum_counts <- titanic %>%
  group_by(s, d) %>%
  summarize(count = n(), .groups = "drop") %>%
  pivot_wider(names_from = d, values_from = count, names_prefix = "d_") %>%
  mutate(
    total = d_1 + d_0,
    wt_ate = total / n_total,          # ATE weights
    wt_att = d_1 / n_treated,          # ATT weights
    wt_atu = d_0 / n_control           # ATU weights
  )

# Step 3: Merge weights with differences
weights_and_differences <- differences %>%
  left_join(stratum_counts, by = c("stratum" = "s"))

# Step 4: Calculate aggregate ATE, ATT, and ATU
ate <- sum(weights_and_differences$diff * weights_and_differences$wt_ate, na.rm = TRUE)
att <- sum(weights_and_differences$diff * weights_and_differences$wt_att, na.rm = TRUE)
atu <- sum(weights_and_differences$diff * weights_and_differences$wt_atu, na.rm = TRUE)

# Output results
list(
  ATE = ate,
  ATT = att,
  ATU = atu
)

# ---- Nearest Neighbors in Multiple Dimensions and Minimized Distance
library(haven)
library(dplyr)

# Load the dataset
url <- "https://github.com/scunning1975/mixtape/raw/master/nnmatch_distance.dta"
data <- read_dta(url)

# View column names to confirm
print(colnames(data))

# Split data into treated and control groups
treated <- data %>% filter(treat == 1)
control <- data %>% filter(treat == 0)

# Initialize a matrix to store distances
distance_matrix <- matrix(NA, nrow = nrow(treated), ncol = nrow(control))

# Calculate pairwise Euclidean distances
for (i in 1:nrow(treated)) {
  for (j in 1:nrow(control)) {
    distance_matrix[i, j] <- sqrt((treated$age[i] - control$age[j])^2 +
                                    (treated$gpa[i] - control$gpa[j])^2)
  }
}

# Find the index of the nearest control for each treated unit
nearest_control_indices <- apply(distance_matrix, 1, which.min)

# Extract matched control observations
matched_control <- control[nearest_control_indices, ]

# Combine treated and matched control units
matched_data <- cbind(
  treated %>% dplyr::select(unitid, age, gpa, earnings),
  matched_control %>% dplyr::select(unitid, age, gpa, earnings) %>%
    rename(Control_Unit = unitid, Control_Age = age, Control_GPA = gpa, Control_Earnings = earnings)
)

# Calculate differences and ATT
matched_data <- matched_data %>%
  mutate(Distance = sqrt((age - Control_Age)^2 + (gpa - Control_GPA)^2),
         Earnings_Diff = earnings - Control_Earnings)

# Calculate ATT
att_manual <- mean(matched_data$Earnings_Diff)
print(matched_data)
print(paste("Manual ATT =", round(att_manual, 2)))

# ---- Bias-Correction Steps Using Outcome Regression Imputation
# Load necessary libraries
library(dplyr)
library(MASS)  # For Mahalanobis distance calculation

# Create the data
data <- data.frame(
  person = c("Andy", "Betty", "Chad", "Doug", "Edith", "Fred", "Gina", "Hank", "Inez", "Janet"),
  y1 = c(200, 250, 150, 300, NA, NA, NA, NA, NA, NA),
  y0 = c(NA, NA, NA, NA, 225, 500, 200, 190, 180, 140),
  d = c(1, 1, 1, 1, 0, 0, 0, 0, 0, 0),
  age = c(23, 27, 29, 22, 27, 32, 26, 26, 28, 29)
)

# Add unit ID and create earnings variable
data <- data %>%
  dplyr::mutate(
    unit = row_number(),
    earnings = ifelse(d == 1, y1, y0)
  )

# Split data into treated and control groups
treated <- data %>% dplyr::filter(d == 1)
control <- data %>% dplyr::filter(d == 0)

# For a single variable, we'll use variance instead of covariance
var_age <- var(data$age)

# Initialize matrices to store distances and matches
distance_matrix <- matrix(NA, nrow = nrow(treated), ncol = nrow(control))
match1 <- numeric(nrow(treated))
match2 <- numeric(nrow(treated))

# Calculate distances (scaled by variance)
for (i in 1:nrow(treated)) {
  for (j in 1:nrow(control)) {
    distance_matrix[i, j] <- (treated$age[i] - control$age[j])^2 / var_age
  }
}

# Find matches (allowing for ties)
for (i in 1:nrow(treated)) {
  sorted_indices <- order(distance_matrix[i,])
  match1[i] <- sorted_indices[1]
  
  # Check if second-best match is equally good
  if (abs(distance_matrix[i, sorted_indices[1]] - 
          distance_matrix[i, sorted_indices[2]]) < 1e-10) {
    match2[i] <- sorted_indices[2]
  }
}

# Calculate matched outcomes
matched_data <- treated %>%
  dplyr::mutate(
    match11 = match1 + nrow(treated),  # Adjust indices to match Stata output
    match12 = ifelse(match2 > 0, match2 + nrow(treated), NA),
    y0_match = ifelse(
      !is.na(match12),
      (control$earnings[match1] + control$earnings[match2]) / 2,
      control$earnings[match1]
    ),
    te = earnings - y0_match
  )

# Display results
print("Matched Data:")
print(as.data.frame(matched_data)[, c("unit", "person", "y1", "y0", "d", "age", 
                                      "earnings", "match11", "match12", "y0_match", "te")])

# Calculate ATT
att <- mean(matched_data$te)
print(paste("ATT =", round(att, 2)))

# Summary statistics of treatment effects
print("Summary of Treatment Effects:")
print(summary(matched_data$te))

# ---- Frisch-Waugh-Lovell Theorem
# Load necessary library
library(dplyr)

# Set seed for reproducibility
set.seed(1500)

# Generate data
n <- 4000
age <- rnorm(n, mean = 25, sd = 2)
gpa <- runif(n, min = 1, max = 4)
gpa <- gpa - mean(gpa) # Center GPA

y0 <- 15000 + 0.5 * age + 1.5 * gpa + rnorm(n, mean = 1000, sd = 250)
y1 <- y0 + 1500 # ATE = 1500

# Create treatment indicator (d)
d <- rep(0, n)
d[1:1500] <- 1 # Assign treatment to the first 1500 units

# Generate earnings
earnings <- d * y1 + (1 - d) * y0

# Create data frame
data <- data.frame(
  age = age,
  gpa = gpa,
  y0 = y0,
  y1 = y1,
  delta = y1 - y0,
  d = d,
  earnings = earnings
)

# Step 1: Auxiliary regression
aux_reg <- fixest::feols(d ~ age + gpa, data = data)
data$dhat <- predict(aux_reg)

# Step 2: Residualize dhat
data$dtilde <- data$d - data$dhat

# Step 3: Regression with residualized variable
fwl_reg <- fixest::feols(earnings ~ dtilde, data = data)
summary(fwl_reg)

# Full multivariate regression for comparison
full_reg <- fixest::feols(earnings ~ d + age + gpa, data = data)
summary(full_reg)

# ---- Practical Guide to Unconfoundedness: NSW Data Exercise
# Load required libraries
library(tidyverse)
library(haven)
library(sandwich)
library(MatchIt)
library(Matching)
library(boot)
library(readstata13)

url <- "https://raw.githubusercontent.com/scunning1975/mixtape/master/"
nsw_data <- read.dta13(str_c(url, "nsw_mixtape.dta"))
cps_data <- read.dta13(str_c(url, "cps_mixtape.dta"))

# Initial analysis on experimental data
fixest::feols(re78 ~ treat, data = nsw_data) %>% summary()
fixest::feols(re75 ~ treat, data = nsw_data) %>% summary()

# Drop treated units from NSW and append CPS controls
nsw_subset <- nsw_data %>% filter(treat == 1)
combined_data <- bind_rows(nsw_subset, cps_data)

# Create new variables
combined_data <- combined_data %>%
  mutate(
    agesq = age^2,
    agecube = age^3,
    edusq = educ^2,
    u74 = ifelse(re74 == 0, 1, 0),
    u75 = ifelse(re75 == 0, 1, 0),
    interaction1 = educ * re74,
    re74sq = re74^2,
    re75sq = re75^2,
    interaction2 = u74 * hisp
  )

# Step 2: Summary statistics by treatment status
combined_data %>%
  group_by(treat) %>%
  summarise(across(
    c(age, educ, marr, nodegree, black, hisp, re74, re75, u74, u75),
    list(mean = mean, sd = sd)
  ))

# Step 3: Estimate propensity score
ps_model <- glm(
  treat ~ age +
    agesq +
    agecube +
    educ +
    edusq +
    marr +
    nodegree +
    black +
    hisp +
    re74 +
    re75 +
    u74 +
    u75 +
    interaction1,
  family = binomial(link = "logit"),
  data = combined_data
)

combined_data$pscore <- predict(ps_model, type = "response")

# Create histogram of propensity scores
ggplot(combined_data, aes(x = pscore, fill = factor(treat))) +
  geom_histogram(position = "identity", alpha = 0.5, bins = 50) +
  labs(
    title = "Distribution of Propensity Score",
    x = "Propensity Score",
    fill = "Treatment"
  ) +
  theme_minimal()

# Step 4: Trim the sample
data_trimmed <- combined_data %>%
  filter(pscore >= 0.1 & pscore <= 0.9)

# Step 5(i): Inverse probability weighting
data_trimmed <- data_trimmed %>%
  mutate(
    ipw = case_when(
      treat == 1 ~ 1,
      treat == 0 ~ pscore / (1 - pscore)
    )
  )

# Weighted regression with robust standard errors
ipw_model <- fixest::feols(re78 ~ treat, data = data_trimmed, weights = ~ipw)
robust_se <- sqrt(diag(vcov(ipw_model, vcov = "HC1")))
summary(ipw_model)
cat("\nRobust standard errors:", robust_se)

# Step 5(ii): Propensity Score Matching
match_out <- matchit(
  treat ~ age +
    agesq +
    agecube +
    educ +
    edusq +
    marr +
    nodegree +
    black +
    hisp +
    re74 +
    re75 +
    u74 +
    u75,
  data = data_trimmed,
  method = "nearest",
  ratio = 1
)

matched_data <- match.data(match_out)
match_result <- fixest::feols(re78 ~ treat, data = matched_data)
summary(match_result)

# Step 5(iii): Nearest neighbor matching without and with bias adjustment

# Create matrix of covariates
X <- as.matrix(data_trimmed[, c(
  "age",
  "agesq",
  "agecube",
  "educ",
  "edusq",
  "marr",
  "nodegree",
  "black",
  "hisp",
  "re74",
  "re75",
  "u74",
  "u75"
)])

# Without bias adjustment
nn_match <- Match(
  Y = data_trimmed$re78,
  Tr = data_trimmed$treat,
  X = X,
  M = 1,
  BiasAdjust = FALSE
)

summary(nn_match)

# With bias adjustment
nn_match_bias <- Match(
  Y = data_trimmed$re78,
  Tr = data_trimmed$treat,
  X = X,
  M = 1,
  BiasAdjust = TRUE
)

summary(nn_match_bias)

# Step 5(iv): Regression adjustment
# Function to calculate KOB ATT
calc_kob_att <- function(data) {
  # Fit separate models for treated and control
  kob_treated <- fixest::feols(
    re78 ~ age +
      agesq +
      agecube +
      educ +
      edusq +
      marr +
      nodegree +
      black +
      hisp +
      re74 +
      re75 +
      u74 +
      u75,
    data = data %>% filter(treat == 1)
  )

  kob_control <- fixest::feols(
    re78 ~ age +
      agesq +
      agecube +
      educ +
      edusq +
      marr +
      nodegree +
      black +
      hisp +
      re74 +
      re75 +
      u74 +
      u75,
    data = data %>% filter(treat == 0)
  )

  # Generate predictions
  data <- data %>%
    mutate(
      mu1 = predict(kob_treated, newdata = data),
      mu0 = predict(kob_control, newdata = data)
    )

  # Calculate ATT
  kob_att <- mean(data$mu1[data$treat == 1] - data$mu0[data$treat == 1])

  return(kob_att)
}

# Bootstrap function
boot_kob <- function(data, indices) {
  d <- data[indices, ]
  return(calc_kob_att(d))
}

# Perform bootstrap
set.seed(123)
boot_results <- boot(data = data_trimmed, statistic = boot_kob, R = 1000)

# Get point estimate and confidence intervals
kob_att <- calc_kob_att(data_trimmed)
kob_ci <- boot.ci(boot_results, type = "perc")

# Print results
cat("Regression Adjustment (KOB) Results:\n")
cat("ATT Estimate:", kob_att, "\n")
cat("Bootstrap SE:", sd(boot_results$t), "\n")
cat("Bootstrap 95% CI:", kob_ci$percent[4], "to", kob_ci$percent[5], "\n")


# Step 6: Falsifications
# New propensity score model
ps_model_fals <- glm(
  treat ~ age +
    agesq +
    agecube +
    educ +
    edusq +
    marr +
    nodegree +
    black +
    hisp +
    re74 +
    u74 +
    interaction1,
  family = binomial(link = "logit"),
  data = combined_data
)

combined_data$new_pscore <- predict(ps_model_fals, type = "response")

# Trim based on new propensity score
data_fals <- combined_data %>%
  filter(new_pscore >= 0.1 & new_pscore <= 0.9)

# 6(i): IPW Falsification
data_fals <- data_fals %>%
  mutate(
    new_ipw = case_when(
      treat == 1 ~ 1,
      treat == 0 ~ new_pscore / (1 - new_pscore)
    )
  )

ipw_fals <- fixest::feols(re75 ~ treat, data = data_fals, weights = ~new_ipw)
robust_se_fals <- sqrt(diag(vcov(ipw_fals, vcov = "HC1")))
summary(ipw_fals)
cat("\nRobust standard errors (falsification):", robust_se_fals)

# 6(ii): PS Matching Falsification
match_fals <- matchit(
  treat ~ age +
    agesq +
    agecube +
    educ +
    edusq +
    marr +
    nodegree +
    black +
    hisp +
    re74 +
    u74,
  data = data_fals,
  method = "nearest",
  ratio = 1
)

matched_fals <- match.data(match_fals)
match_result_fals <- fixest::feols(re75 ~ treat, data = matched_fals)
summary(match_result_fals)

# 6(iii): Abadie-Imbens NN Matching Falsification
# Create matrix of covariates for falsification
X_fals <- as.matrix(data_fals[, c(
  "age",
  "agesq",
  "agecube",
  "educ",
  "edusq",
  "marr",
  "nodegree",
  "black",
  "hisp",
  "re74",
  "u74"
)])

# Without bias adjustment
nn_match_fals <- Match(
  Y = data_fals$re75,
  Tr = data_fals$treat,
  X = X_fals,
  M = 1,
  BiasAdjust = FALSE
)

summary(nn_match_fals)

# With bias adjustment
nn_match_bias_fals <- Match(
  Y = data_fals$re75,
  Tr = data_fals$treat,
  X = X_fals,
  M = 1,
  BiasAdjust = TRUE
)

summary(nn_match_bias_fals)

# 6(iv): Regression adjustment Falsification using KOB
# Function to calculate KOB ATT for falsification
calc_kob_att_fals <- function(data) {
  # Fit separate models for treated and control
  kob_treated <- fixest::feols(
    re75 ~ age +
      agesq +
      agecube +
      educ +
      edusq +
      marr +
      nodegree +
      black +
      hisp +
      re74 +
      u74,
    data = data %>% filter(treat == 1)
  )

  kob_control <- fixest::feols(
    re75 ~ age +
      agesq +
      agecube +
      educ +
      edusq +
      marr +
      nodegree +
      black +
      hisp +
      re74 +
      u74,
    data = data %>% filter(treat == 0)
  )

  # Generate predictions
  data <- data %>%
    mutate(
      mu1 = predict(kob_treated, newdata = data),
      mu0 = predict(kob_control, newdata = data)
    )

  # Calculate ATT
  kob_att <- mean(data$mu1[data$treat == 1] - data$mu0[data$treat == 1])

  return(kob_att)
}

# Bootstrap function
boot_kob_fals <- function(data, indices) {
  d <- data[indices, ]
  return(calc_kob_att_fals(d))
}

# Perform bootstrap
set.seed(123)
boot_results_fals <- boot(data = data_fals, statistic = boot_kob_fals, R = 1000)

# Get point estimate and confidence intervals
kob_att_fals <- calc_kob_att_fals(data_fals)
kob_ci_fals <- boot.ci(boot_results_fals, type = "perc")

# Print results
cat("Regression Adjustment (KOB) Falsification Results:\n")
cat("ATT Estimate:", kob_att_fals, "\n")
cat("Bootstrap SE:", sd(boot_results_fals$t), "\n")
cat(
  "Bootstrap 95% CI:",
  kob_ci_fals$percent[4],
  "to",
  kob_ci_fals$percent[5],
  "\n"
)
