# ---- Equivalence between regression and comparison of means
library(dplyr)
#library(readxl)
#library(plyr)
library(ggplot2)
#library(xtable)
#library(tidyr)
library(haven)
library(sandwich)
library(lmtest)

data <- read_dta("data/Bari_et_al_2024.dta")

# Keep only observations where wave == 1
data_wave1 <- subset(data, wave == 1)

# Linear regression model with robust errors
model <- lm(biz_ta ~ A, data = data_wave1)
robust_se <- vcovHC(model, type = "HC2")

coeftest(model, vcov = robust_se)

# ---- Equivalence between regression and comparison of means
coef_treatment <- coef(model)["A"]

print(coef_treatment)

# ---- Equivalence between regression and comparison of means
# mean for the treatment group
mean_treatment <- mean(data_wave1$biz_ta[data_wave1$A == 1], na.rm = TRUE)

# mean for the control group
mean_control <- mean(data_wave1$biz_ta[data_wave1$A == 0], na.rm = TRUE)

# difference in means
diff_means <- mean_treatment - mean_control


cat("Coefficient for treatment in regression:", coef_treatment, "\n")

# ---- Equivalence between regression and comparison of means
cat("Difference in means (Treatment - Control):", diff_means, "\n")

# ---- Equivalence between regression and comparison of means
cat("The coefficient from the regression should be equal to the difference in means to demonstrate equivalence.\n")

# ---- Heterogeneity by a baseline covariate \(X\)
data$temp    <- ifelse(data$wave == 0, data$mpall, NA)
data$manage  <- ave(data$temp, data$id, FUN = function(x) mean(x, na.rm = TRUE))
data$manage  <- data$manage - mean(data$manage, na.rm = TRUE)
data$Amanage <- data$A * data$manage

summary(data$Amanage)

# ---- Heterogeneity by a baseline covariate \(X\)
model <- lm(biz_ta ~ A + manage + Amanage, data = data, subset = (wave == 1))
coeftest(model, vcov = vcovHC(model, type = "HC2"))

# ---- Heterogeneity by a baseline covariate \(X\)
df_pred <- data %>%
  filter(wave == 1) %>%
  mutate(yhat = predict(model, newdata = .))

ggplot(df_pred, aes(x = manage, y = yhat, color = factor(A), linetype = factor(A))) +
  geom_line(size = 1) +
  scale_color_manual(values = c("blue", "red"),
                     labels = c("Untreated", "Treated")) +
  scale_linetype_manual(values = c("dashed", "solid"),
                        labels = c("Untreated", "Treated")) +
  labs(x = "manage",
       y = "Linear prediction",
       color = "",
       linetype = "") +
  theme_minimal() +
  theme(legend.position = "bottom")

# ---- An Exact p-value
data <- data.frame(
  Y = c(34, 27, 29, 14, 18, 24),
  W = c(1, 1, 1, 0, 0, 0)
)

# ---- An Exact p-value
mean_Y1 <- mean(data$Y[data$W == 1])
mean_Y0 <- mean(data$Y[data$W == 0])

tau_hat <- mean_Y1 - mean_Y0

cat("Treatment effect is:", tau_hat, "\n")

# ---- An Exact p-value
permutations <- data.frame(
  permutation = 1:20,
  effect = NA_real_
)
print(permutations)

# ---- An Exact p-value
combs <- combn(1:6, 3)

effect <- numeric(ncol(combs))

# Loop through permutations
for (j in seq_len(ncol(combs))) {
  
  treated_indices <- combs[, j]
  
  
  Wperm <- rep(0, 6)
  Wperm[treated_indices] <- 1
  
  # Regression
  model <- lm(Y ~ Wperm, data = data.frame(Y = data$Y, Wperm = Wperm))
  effect[j] <- coef(model)["Wperm"]

  cat("Treated units are:", paste(treated_indices, collapse = ", "), "\n")
}

# ---- An Exact p-value
permutations <- data.frame(
  permutation = seq_along(effect),
  effect = effect
)

# ---- An Exact p-value
effect1 <- permutations$effect[1]

# one-sided test
p1side <- mean(permutations$effect >= effect1)

# two sided test
p2side <- mean(abs(permutations$effect) >= abs(effect1))

# Show p-values
cat("One sided p-value:", p1side, "\n")

# ---- An Exact p-value
cat("Two sided p-value:", p2side, "\n")

# ---- An Exact p-value
library(ggplot2)

ggplot(permutations, aes(x = effect)) +
  geom_histogram(bins = 10, fill = "lightblue", color = "black") +
  geom_vline(xintercept = 11.333, color = "red", linewidth = 1, linetype = "solid") +
  labs(
    title = "Permutation Distribution of Treatment Effects",
    x = "Effect",
    y = "Count"
  ) +
  theme_minimal()

# ---- A Real Example
library(readr)
library(lmtest)
library(sandwich)

data <- read_csv("data/Banerjee_et_al_2021.csv")

# ---- A Real Example
model <- lm(asset_ind_tot_el1 ~ treatment, data = data)

coeftest(model, vcov = vcovHC(model, type = "HC1"))

# ---- A Real Example
assetEffect <- coef(model)["treatment"]

print(assetEffect)

# ---- A Real Example
model_fin <- lm(ind_fin_el1 ~ treatment, data = data)

coeftest(model_fin, vcov = vcovHC(model_fin, type = "HC1"))

# ---- A Real Example
finEffect <- coef(model_fin)["treatment"]

print(finEffect)

# ---- A Real Example
table(data$treatment)

# ---- A Real Example
set.seed(121316)
data$epsilon <- rnorm(nrow(data))
data <- data[order(data$epsilon), ]

data$Wperm <- c(rep(1, 525), rep(0, nrow(data) - 525))

model_perm <- lm(asset_ind_tot_el1 ~ Wperm, data = data)
coeftest(model_perm, vcov = vcovHC(model_perm, type = "HC1"))

# ---- A Real Example
data$Wperm <- NULL
data$epsilon <- NULL

# ---- A Real Example
Npermut <- 10000
pval <- 0

set.seed(121316)

for (i in 1:Npermut) {
  epsilon <- rnorm(nrow(data))
  idx <- order(epsilon)
  Wperm <- numeric(nrow(data))
  # N = 525 treated units hardcoded in.  To generalise, calculate from original data
  Wperm[idx[1:525]] <- 1
  
  model_i <- lm(asset_ind_tot_el1 ~ Wperm, data = data.frame(asset_ind_tot_el1 = data$asset_ind_tot_el1, Wperm = Wperm))
  
  if (abs(coef(model_i)["Wperm"]) > abs(assetEffect)) {
    pval <- pval + 1
  }
}

cat(pval, "\n")

# ---- A Real Example
cat(pval / Npermut, "\n")

# ---- A Real Example
randomisation_inference <- function(varname, data, Npermut = 10000) {
  formula_str <- as.formula(paste(varname, "~ treatment"))
  model_obs <- lm(formula_str, data = data)
  obs_effect <- coef(model_obs)["treatment"]

  pval <- 0
  set.seed(121316)

  for (i in 1:Npermut) {
    epsilon <- rnorm(nrow(data))
    idx <- order(epsilon)
    Wperm <- numeric(nrow(data))
    Wperm[idx[1:525]] <- 1

    model_perm <- lm(data[[varname]] ~ Wperm)
    if (abs(coef(model_perm)["Wperm"]) > abs(obs_effect)) {
      pval <- pval + 1
    }
  }

  p_value <- pval / Npermut

  cat("The observed effect of", varname, "is", obs_effect, "and its p-value is", p_value, "\n")
}

# ---- A Real Example
randomisation_inference("ind_fin_el1", data)

# ---- A Real Example
randomisation_inference("asset_ind_tot_el1", data)

# ---- Code Call-out 2.3: Bootstrap
library(haven)
library(dplyr)

data <- read_dta("data/Chong_et_al_2016.dta")

head(select(data, student_id, hhid, treat), 5)

# ---- Code Call-out 2.3: Bootstrap
data_clean <- data %>%
  filter(!is.na(wii_total) & !is.na(treat))

model <- lm(wii_total ~ treat, data = data_clean)

summary(model)

# ---- Code Call-out 2.3: Bootstrap
library(lmtest)
library(sandwich)

model <- lm(wii_total ~ treat, data = data_clean)

coeftest(model, vcov = vcovHC(model, type = "HC2"))

# ---- Code Call-out 2.3: Bootstrap
set.seed(121316)

data_bootstrap <- data_clean %>%
  slice_sample(n = nrow(data_clean), replace = TRUE)

head(select(data_bootstrap, student_id, hhid, treat), 5)

# ---- Code Call-out 2.3: Bootstrap
model_bootstrap <- lm(wii_total ~ treat, data = data_bootstrap)
summary(model_bootstrap)

# ---- Code Call-out 2.3: Bootstrap
set.seed(121316)

taus <- numeric(1000)

for (i in 1:1000) {
  data_bootstrap <- data_clean %>%
    slice_sample(n = nrow(data_clean), replace = TRUE)
  
  model <- lm(wii_total ~ treat, data = data_bootstrap)
  
  taus[i] <- coef(model)["treat"]
}

# ---- Code Call-out 2.3: Bootstrap
taus_df <- data.frame(taus = taus)

# ---- Code Call-out 2.3: Bootstrap
library(ggplot2)

p25 <- quantile(taus_df$taus, 0.025)
p975 <- quantile(taus_df$taus, 0.975)

ggplot(taus_df, aes(x = taus)) +
  geom_density(fill = "lightblue", alpha = 0.5) +
  geom_vline(xintercept = c(p25, p975), color = "red", linetype = "dashed") +
  geom_vline(xintercept = 57.46253, color = "grey40", linetype = "solid", linewidth = 1) +
  labs(
    title = expression(tau ~ " Empirical Distribution"),
    x = expression(tau),
    y = "Density"
  ) +
  scale_x_continuous(labels = scales::number_format(accuracy = 0.01)) +
  theme_minimal()

# ---- Code Call-out 2.3: Bootstrap
# Var
var_estimate <- var(taus_df$taus)
sd_estimate <- sd(taus_df$taus)

# Percentils 2.5% y 97.5%
ci <- quantile(taus_df$taus, c(0.025, 0.975))

cat(
  "The variance estimate is:", round(var_estimate, 4), 
  " as such, the standard error estimate is:", round(sd_estimate, 4), "\n"
)

# ---- Code Call-out 2.3: Bootstrap
cat(
  "The empirical 95% confidence interval is: [",
  round(ci[1], 4), ",", round(ci[2], 4), "].\n"
)
