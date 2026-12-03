# ---- Code Call-out 5.1: Treatment Assignment with Imperfect Compliance
library(dplyr)
data <- read.csv(file = "data/Finkelstein_et_al_2012.csv")
# Rename variables
data <- data |> rename(Y = er_any_12m,
                       D = ohp_all_ever_survey,
                       Z = treatment) |>
  filter(!is.na(Y))

# ---- Code Call-out 5.1: Treatment Assignment with Imperfect Compliance
itt_model <- lm(data = data, weights = weight_12m,
                formula = Y ~ Z + ddddraw_sur_2 + ddddraw_sur_3 +
                  ddddraw_sur_4 + ddddraw_sur_5 + ddddraw_sur_6 +
                  ddddraw_sur_7 + dddnumhh_li_2 + dddnumhh_li_3 +
                  ddddraXnum_2_2 + ddddraXnum_2_3 + ddddraXnum_3_2 +
                  ddddraXnum_3_3 + ddddraXnum_4_2 + ddddraXnum_5_2 +
                  ddddraXnum_6_2 + ddddraXnum_7_2) # 0.0064751
library(sandwich)
library(lmtest)
coeftest(x = itt_model, vcov. = vcovCL, 
         cluster = ~ household_id)['Z',]

# ---- Manually Estimating 2SLS: Right Estimates, Wrong Standard Errors
first <- lm(data = data, weights = weight_12m,
            formula = D ~ Z + ddddraw_sur_2 + ddddraw_sur_3 +
              ddddraw_sur_4 + ddddraw_sur_5 + ddddraw_sur_6 +
              ddddraw_sur_7 + dddnumhh_li_2 + dddnumhh_li_3 +
              ddddraXnum_2_2 + ddddraXnum_2_3 + ddddraXnum_3_2 +
              ddddraXnum_3_3 + ddddraXnum_4_2 + ddddraXnum_5_2 +
              ddddraXnum_6_2 + ddddraXnum_7_2)
coeftest(x = first, vcov. = vcovCL, 
         cluster = ~ household_id)['Z',]

# ---- Manually Estimating 2SLS: Right Estimates, Wrong Standard Errors
seconddf <- data
seconddf$D_hat <- first$fitted.values
second <- lm(data = seconddf, weights = weight_12m,
             formula = Y ~ D_hat + ddddraw_sur_2 + ddddraw_sur_3 +
               ddddraw_sur_4 + ddddraw_sur_5 + ddddraw_sur_6 +
               ddddraw_sur_7 + dddnumhh_li_2 + dddnumhh_li_3 +
               ddddraXnum_2_2 + ddddraXnum_2_3 + ddddraXnum_3_2 +
               ddddraXnum_3_3 + ddddraXnum_4_2 + ddddraXnum_5_2 +
               ddddraXnum_6_2 + ddddraXnum_7_2)
coeftest(x = second, vcov. = vcovCL, 
         cluster = ~ household_id)['D_hat',]

# ---- Manually Estimating 2SLS: Right Estimates, Wrong Standard Errors
library(AER)
res_2sls <- ivreg(data = data, 
              formula = Y ~ D + ddddraw_sur_2 + ddddraw_sur_3 +
              ddddraw_sur_4 + ddddraw_sur_5 + ddddraw_sur_6 +
              ddddraw_sur_7 + dddnumhh_li_2 + dddnumhh_li_3 +
              ddddraXnum_2_2 + ddddraXnum_2_3 + ddddraXnum_3_2 +
              ddddraXnum_3_3 + ddddraXnum_4_2 + ddddraXnum_5_2 +
              ddddraXnum_6_2 + ddddraXnum_7_2 |
                Z + ddddraw_sur_2 + ddddraw_sur_3 +
              ddddraw_sur_4 + ddddraw_sur_5 + ddddraw_sur_6 +
              ddddraw_sur_7 + dddnumhh_li_2 + dddnumhh_li_3 +
              ddddraXnum_2_2 + ddddraXnum_2_3 + ddddraXnum_3_2 +
              ddddraXnum_3_3 + ddddraXnum_4_2 + ddddraXnum_5_2 +
              ddddraXnum_6_2 + ddddraXnum_7_2,
        weights = weight_12m)
coeftest(x = res_2sls, vcov. = vcovCL,
         cluster = ~ household_id)['D',]

# ---- 2SLS as the Reduced Form Divided by the First Stage: Indirect Least Squares
itt_model$coefficients['Z'] / first$coefficients['Z']

# ---- 2SLS, IV and the Wald Estimator: Equivalent in Setting with a Binary IV and no Covariates
res_2sls <- ivreg(data = data, 
              formula = Y ~ D | Z)
#print(paste0("The 2sls estimate is: ", res_2sls$coefficients["D"])

# ---- 2SLS, IV and the Wald Estimator: Equivalent in Setting with a Binary IV and no Covariates
YZ1 <- mean(data$Y[data$Z == 1])
YZ0 <- mean(data$Y[data$Z == 0])

DZ1 <- mean(data$D[data$Z == 1])
DZ0 <- mean(data$D[data$Z == 0])

print(paste0("The Wald estimate is: ", (YZ1-YZ0)/(DZ1-DZ0)))

# ---- 2SLS, IV and the Wald Estimator: Equivalent in Setting with a Binary IV and no Covariates
CovYZ = cov(data$Y, data$Z)

CovDZ = cov(data$D, data$Z)

print(paste0("The IV estimate is:", (CovYZ)/(CovDZ)))

# ---- Code Call-out 5.2: Characterising Compliers
rm(list = ls())
clingingsmith <- read.csv(
  "data/Clingingsmith_et_al_2009.csv",
  header = TRUE,
  sep = ",",
  stringsAsFactors = FALSE
)
head(clingingsmith)

# ---- Code Call-out 5.2: Characterising Compliers
library(dplyr)
clingingsmith <- select(clingingsmith, success, hajj2006, female, age, urban, literate)

# ---- Code Call-out 5.2: Characterising Compliers
clingingsmith <- rename(clingingsmith, D = hajj2006, Z = success)

# ---- Code Call-out 5.2: Characterising Compliers
model <- lm(D ~ Z, data = clingingsmith)
summary(model)

# ---- Code Call-out 5.2: Characterising Compliers
cat("Rate of Hajj among individuals who are successful in the visa:\n")

# ---- Code Call-out 5.2: Characterising Compliers
cat(coef(model)["(Intercept)"] + coef(model)["Z"], "\n")

# ---- Covariate Means
clingingsmith <- clingingsmith %>%
  mutate(
    illiterate = 1 - literate,
    rural      = 1 - urban
  )

# ---- Covariate Means
vars <- c("age","female","illiterate","urban","rural")
full_means <- clingingsmith %>% summarise(across(all_of(vars), ~mean(.x, na.rm = TRUE)))
stat_df <- as.matrix(data.frame(
  `Full Sample` = as.numeric(full_means),
  Compliers     = NA_real_,
  row.names     = names(full_means)
))
stat_df

# ---- Computing Abadie’s Kappa
model <- glm(Z ~ female + age + urban + literate,
             family = binomial(link = "probit"),
             data = clingingsmith)
clingingsmith$PrZ1 <- predict(model, type = "response")
clingingsmith$PrZ0 <- 1 - clingingsmith$PrZ1

# ---- Computing Abadie’s Kappa
clingingsmith <- clingingsmith %>%
  mutate(Kappa = 1 - (D * (1 - Z)) / PrZ0 - ((1 - D) * Z) / PrZ1)

# ---- Computing Abadie’s Kappa
library(ggplot2)
ggplot(clingingsmith, aes(x = Kappa)) +
  geom_histogram(
    aes(y = after_stat(count / sum(count))),
    bins = 30,
    color = "black",
    fill  = "lightgrey"
  ) +
  labs(
    x     = "Abadie's Kappa",
    y     = ""
  ) +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.01)) +
  theme_classic()

# ---- Computing Abadie’s Kappa
summary(clingingsmith[, c("PrZ0", "PrZ1")])

# ---- Covariate Means among compliers
library(dplyr)
library(tibble)
library(tidyr)

PrD1 <- mean(clingingsmith$Kappa, na.rm = TRUE)

stat_df <- stat_df %>%
  as.data.frame() %>%
  rownames_to_column(var = "covariate") %>%
  left_join(
    clingingsmith %>%
      mutate(across(c(age, female, illiterate, urban, rural), ~ . * Kappa)) %>%
      summarise(across(c(age, female, illiterate, urban, rural),
                       ~ mean(.x, na.rm = TRUE) / PrD1)) %>%
      pivot_longer(everything(), names_to = "covariate", values_to = "Compliers"),
    by = "covariate"
  ) %>%
  column_to_rownames(var = "covariate")

stat_df

# ---- Code Call-out 5.3: Average Causal Response Functions
data <- read.csv(file = "data/Bhalotra_Clarke_2020.csv")

# ---- Code Call-out 5.3: Average Causal Response Functions
for (k in 4:11) {
  data[,paste0('fert', k)] <- as.numeric(data$fert >= k)
}

# ---- Code Call-out 5.3: Average Causal Response Functions
library(dplyr)
dataDHS <- data |> filter(datasource == "DHS")

# ---- Code Call-out 5.3: Average Causal Response Functions
# Country code
dataDHS$num_cou <- as.factor(dataDHS$X_cou)

# Contraceptive intent code
dataDHS$num_contracep_intent <- as.factor(dataDHS$contracep_intent)

# Dummies for birth order
for (i in unique(dataDHS$bord)) {
  dataDHS[,paste0("bord", i)] <- if_else(dataDHS$bord == i, 1, 0)
}

# Dummies for mother's age
for (i in sort(unique(dataDHS$motherage))) {
  dataDHS[,paste0('mage',i)] <- if_else(dataDHS$motherage == i, 1, 0)
}

# Variables as factor
dataDHS <- dataDHS |> 
  mutate(year_birth = as.factor(year_birth),
         age = as.factor(age))

# Keep families with 3+ childs
dataDHS <- dataDHS |> filter(three_plus == 1)

# ---- Code Call-out 5.3: Average Causal Response Functions
ACR <- data.frame(Child = 4:11, Point = NA, SE = NA, UB = NA, LB = NA)

# ---- Code Call-out 5.3: Average Causal Response Functions
# Libraries to clutered standard errors
library(lmtest)
library(sandwich)

for (i in 4:11) {
  # Define formula to estimate
  fml <- as.formula(paste0("fert", i, " ~ twin_three_fam + ",
                           "malec + C(num_cou) + C(year_birth) + ",
                           "C(age) + C(num_contracep_intent) + bord2 + ",
                           paste0('mage', 1:44, collapse = " + "), 
                           " + agefirstbirth"))
  
  # Estimate
  model <- lm(data = dataDHS, formula = fml, weights = sweight)
  
  # Store result
  ACR$Point[i-3] <- model$coefficients["twin_three_fam"]
  
  # Get standard error
  ACR$SE[i-3] <- coeftest(x = model, 
                          vcov. = vcovCL(model, cluster = ~id))["twin_three_fam", 
                                                          "Std. Error"]
  ACR$UB[i-3] <- ACR$Point[i-3] + qnorm(p = 0.975) * ACR$SE[i-3]
  ACR$LB[i-3] <- ACR$Point[i-3] + qnorm(p = 0.025) * ACR$SE[i-3]
}

# ---- Code Call-out 5.3: Average Causal Response Functions
library(ggplot2)
ggplot(data = ACR) + geom_point(aes(x = Child, y = Point)) +
  geom_line(aes(x = Child, y = Point), color = 'blue') +
  geom_errorbar(aes(ymin = LB, ymax = UB, x = Child), width = 0.2) +
  geom_hline(yintercept = 0, color = 'red', linetype = 'dashed') +
  scale_x_continuous(limits = c(3.8,11.2), breaks = seq(4, 11, 1),
                     labels = paste0(seq(4,11,1), "+"), expand = c(0,0)) +
  scale_y_continuous(limits = c(0, 0.4)) +
  labs(y = "Estimate", x = "Number of Children")

# ---- Code Call-out 5.3: Average Causal Response Functions
# Select USA data
dataNHIS <- data |> filter(datasource == "NHIS")

# Dummies for controls

## Mother Age
aux <- sort(unique(dataNHIS$motherage))
for (i in 1:length(aux)) {
  dataNHIS[,paste0("A_mage", i)] <- if_else(dataNHIS$motherage == aux[i], 1, 0)
}

## Survey year
aux <- sort(unique(dataNHIS$surveyyear))
for (i in 1:length(aux)) {
  dataNHIS[,paste0("B_syear", i)] <- if_else(dataNHIS$surveyyear == aux[i], 1, 
                                             0)
}

## Age interview
aux <- sort(unique(dataNHIS$ageinterview))
for (i in 1:length(aux)) {
  dataNHIS[,paste0("B_Bdate", i)] <- if_else(dataNHIS$ageinterview == aux[i], 1, 
                                             0)
}

## Region
aux <- sort(unique(dataNHIS$region))
for (i in 1:length(aux)) {
  dataNHIS[,paste0("B_region", i)] <- if_else(dataNHIS$region == aux[i], 1, 0)
}

## Mother Race
aux <- sort(unique(dataNHIS$motherrace))
for (i in 1:length(aux)) {
  dataNHIS[,paste0("B_mrace", i)] <- if_else(dataNHIS$motherrace == aux[i], 1, 
                                             0)
}

## Child sex
dataNHIS <- dataNHIS |> mutate(childsex = if_else(childsex == "1 Male",
                                                  1, 2))

# Keep if has at least three childs
dataNHIS <- dataNHIS |> filter(three_plus == 1)

# Keep relevant variables
dataNHIS <- dataNHIS |> select(starts_with("fert"), twin_three_fam, 
                               agefirstbirth, starts_with("A_"), 
                               starts_with("B_"), childsex, sweight, mid)

# Data frame to store results
ACR <- data.frame(Child = 4:11, Point = NA, SE = NA, UB = NA, LB = NA)

# Estimate
for (i in 4:11) {
  # Data with relevant fert variable
  aux <- dataNHIS # Auxiliary data frame
  dropnames <- paste0("fert", setdiff(4:11, i)) # Fert dummies to drop
  aux <- aux[, !(colnames(aux) %in% dropnames)] # Drop dummies
  aux <- aux[, -1] # Drop fert column
  
  # Define formula to estimate
  fml <- as.formula(paste0("fert", i, " ~ . - sweight - mid"))
  
  # Estimate
  model <- lm(data = aux, formula = fml, weights = sweight)
  
  # Store result
  ACR$Point[i-3] <- model$coefficients["twin_three_fam"]
  
  # Get standard error
  ACR$SE[i-3] <- coeftest(x = model, 
                          vcov. = vcovCL(model, cluster = ~mid))["twin_three_fam", 
                                                          "Std. Error"]
  ACR$UB[i-3] <- ACR$Point[i-3] + qnorm(p = 0.975) * ACR$SE[i-3]
  ACR$LB[i-3] <-  ACR$Point[i-3] + qnorm(p = 0.025) * ACR$SE[i-3]
}

# Plot results
ggplot(data = ACR) + geom_point(aes(x = Child, y = Point)) +
  geom_line(aes(x = Child, y = Point), color = 'blue') +
  geom_errorbar(aes(ymin = LB, ymax = UB, x = Child), width = 0.2) +
  geom_hline(yintercept = 0, color = 'red', linetype = 'dashed') +
  scale_x_continuous(limits = c(3.8,11.2), breaks = seq(4, 11, 1),
                     labels = paste0(seq(4,11,1), "+"), expand = c(0,0)) +
  scale_y_continuous(limits = c(-0.01, 0.8)) +
  labs(title = "Average Causal Response Function for Twin Birth",
       subtitle = "USA", y = "Estimate", x = "Number of Children")

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
rm(list = ls())
library(haven)
df <- read_dta("data/Duflo_et_al_2024.dta")
df <- df[df$e2_testtaker == 1, ]

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
library(estimatr)

model_iv <- iv_robust(
  e2_engmath_ASER_theta ~ female + factor(strata) + tarl | female + factor(strata) + anytreat,
  data = df,
  clusters = schcode
)

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
df$Z1 <- df$anytreat * df$female
df$Z2 <- df$anytreat * (1 - df$female)

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
model_iv2 <- iv_robust(
  e2_engmath_ASER_theta ~ female + tarl | female + Z1 + Z2,
  data = df,
  clusters = schcode
)
IV2SLS <- coef(model_iv2)["tarl"]

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
# IV for female == 1
model_iv1 <- iv_robust(
  e2_engmath_ASER_theta ~ tarl | anytreat,
  data    = subset(df, female == 1),
  clusters = schcode
)
IV1 <- coef(model_iv1)["tarl"]

# IV for female == 0
model_iv2 <- iv_robust(
  e2_engmath_ASER_theta ~ tarl | anytreat,
  data    = subset(df, female == 0),
  clusters = schcode
)
IV2 <- coef(model_iv2)["tarl"]

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
model_ols <- lm(tarl ~ Z1 + Z2 + female,
                data       = df,
                na.action  = na.exclude)

# get a Dhat for each row of df
df$Dhat <- predict(model_ols)

V1 <- var(df$Dhat[df$female == 1], na.rm = TRUE)
V2 <- var(df$Dhat[df$female == 0], na.rm = TRUE)

# check
V1; V2

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
P1 <- mean(df$female, na.rm = TRUE)
P2 <- 1 - P1
Vtot <- P1 * V1 + P2 * V2
omega1 <- P1 * V1 / Vtot
omega2 <- P2 * V2 / Vtot

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
IVweighted <- IV1 * omega1 + IV2 * omega2
cat(sprintf("Original 2SLS is %9.5f\n", IV2SLS))

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
cat(sprintf("Weighted IV is %9.5f\n", IVweighted))

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
df <- df[, !(names(df) %in% c("Z1", "Z2", "Dhat"))]
stratvals <- unique(df$strata)
i <- 1
for (s in stratvals) {
  for (w in c(0, 1)) {
    Xi <- paste0("X", i)
    Zi <- paste0("Z", i)
    df[[Xi]] <- as.integer(df$strata == s & df$female == w)
    df[[Zi]] <- df[[Xi]] * df$anytreat
    subset_anytreat <- df$anytreat[df[[Xi]] == 1]
    if (length(subset_anytreat) > 0 && sd(subset_anytreat, na.rm = TRUE) == 0) {
      df[[Xi]] <- NULL
      df[[Zi]] <- NULL
    }
    i <- i + 1
  }
}
for (v in c("X33", "Z33", "X34", "Z34")) {
  if (v %in% names(df)) df[[v]] <- NULL
}

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
X_vars <- grep("^X\\d+$", names(df), value = TRUE)
Z_vars <- grep("^Z\\d+$", names(df), value = TRUE)


controls   <- paste(X_vars, collapse = " + ")
instruments <- paste(Z_vars, collapse = " + ")
fml <- as.formula(
  paste0("e2_engmath_ASER_theta ~ tarl + ", controls,
         " | ", controls, " + ", instruments)
)

# Run the 2SLS IV regression with clustering by schcode
library(estimatr)
model_iv_all <- iv_robust(
  formula  = fml,
  data     = df,
  clusters = schcode
)

IV2SLS <- coef(model_iv_all)["tarl"]

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
X_vars <- grep("^X\\d+$", names(df), value = TRUE)

IV_list <- list()

for (var in X_vars) {
  subset_df <- subset(df, df[[var]] == 1)
  model_iv <- iv_robust(
    e2_engmath_ASER_theta ~ tarl | anytreat,
    data     = subset_df,
    clusters = schcode
  )
  IV_list[[var]] <- coef(model_iv)["tarl"]
}


for (var in names(IV_list)) {
  assign(paste0("IV", var), IV_list[[var]])
}

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
X_vars <- grep("^X\\d+$", names(df), value = TRUE)
Z_vars <- grep("^Z\\d+$", names(df), value = TRUE)
fs_vars <- c(Z_vars, X_vars)
fml_fs <- as.formula(paste("tarl ~", paste(fs_vars, collapse = " + ")))
model_fs <- lm(fml_fs, data = df, na.action = na.exclude)
df$Dhat <- predict(model_fs, newdata = df)
Vtot <- 0
for(var in X_vars) {
  assign(paste0("V", var), var(df$Dhat[df[[var]] == 1], na.rm = TRUE))
  assign(paste0("P", var), mean(df[[var]], na.rm = TRUE))
  Vtot <- Vtot + get(paste0("P", var)) * get(paste0("V", var))
}

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
IVweight <- 0
omega <- 0
for (var in X_vars) {
  omega_var <- get(paste0("P", var)) * get(paste0("V", var)) / Vtot
  omega <- omega + omega_var
  IVweight <- IVweight + get(paste0("IV", var)) * omega_var
}
cat(sprintf("Confirming weights: %9.5f\n", omega))

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
cat(sprintf("Original 2SLS is %9.5f\n", IV2SLS))

# ---- Code Call-out 5.4: Fully Saturating a Model with Controls
cat(sprintf("Weighted IV is %9.5f\n", IVweight))
