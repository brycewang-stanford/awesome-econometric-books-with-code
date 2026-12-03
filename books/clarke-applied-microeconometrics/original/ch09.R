# ---- Baselines estimates without regularization
library(readr)
library(dplyr)
library(glmnet)
library(sandwich)
library(lmtest)
library(ggplot2)

data <- read_csv("data/Farrell_2015.csv")

# ---- Baselines estimates without regularization
# Experimental sample (NSW)
data %>% filter(nsw == 1) %>% count(treat)

# ---- Baselines estimates without regularization
# Observational sample (PSID)
data %>% filter(nsw == 0) %>% count(treat)

# ---- Baselines estimates without regularization
model_exp <- lm(y ~ treat, data = data %>% filter(nsw == 1))
coeftest(model_exp, vcov = vcovHC(model_exp, type = "HC1"))

# ---- Baselines estimates without regularization
psid <- data %>% filter(nsw == 0)

covariates              <- paste0("v", 3:12)
continuous_interactions <- paste0("v", 13:34)
dummy_interactions      <- paste0("v", 35:48)
polynomials             <- paste0("v", 49:173)

all_vars <- c(covariates, continuous_interactions, dummy_interactions, polynomials)

# ---- Baselines estimates without regularization
model_naive <- lm(y ~ treat, data = psid)
coeftest(model_naive, vcov = vcovHC(model_naive, type = "HC1"))

# ---- Baselines estimates without regularization
Observational_All_Covariates <- lm(y ~ treat + . - nsw - v3 - v4 - v8 - v9, data = psid)
coeftest(Observational_All_Covariates, vcov = vcovHC(Observational_All_Covariates, type="HC1"))

# ---- Lasso Selection (with an arbitrary penalty)
# Prepare matrices (glmnet requires matrix input)
X <- as.matrix(psid[, all_vars])
y <- psid$y

# Lasso selection with lambda value of 10
lasso_lambda10 <- glmnet(X, y, alpha = 1, lambda = 10)
print(lasso_lambda10)

# ---- Lasso Selection (with an arbitrary penalty)
# Lasso selected variables (with an arbitrary penalty of 10)
coef_10 <- coef(lasso_lambda10)
selected_10 <- rownames(coef_10)[which(coef_10 != 0)]
cat("Number of selected covariates:", length(selected_10) - 1, "\n")  # subtract intercept

# ---- Lasso Selection (with an arbitrary penalty)
coef_10[selected_10, ]

# ---- Lasso Selection (with an arbitrary penalty)
# Selecting an arbitrary penalty of 1000
lasso_lambda1000 <- glmnet(X, y, alpha = 1, lambda = 1000)
coef_1000 <- coef(lasso_lambda1000)
selected_1000 <- rownames(coef_1000)[which(coef_1000 != 0)]
cat("Number of selected covariates:", length(selected_1000) - 1, "\n")

# ---- Lasso Selection (with an arbitrary penalty)
coef_1000[selected_1000, ]

# ---- Lasso Selection (with an arbitrary penalty)
# Coefficient paths for each L1 norm
lasso_path <- glmnet(X, y, alpha = 1)
plot(lasso_path, xvar = "lambda", label = FALSE, col = adjustcolor("purple", alpha = 0.5))

# ---- Choosing \(\lambda\) by Cross-Validation
set.seed(12131627)
cv_lasso <- cv.glmnet(X, y, alpha = 1, nfolds = 10)

# Display selected covariates at lambda.min
coef_cv <- coef(cv_lasso, s = "lambda.min")
selected_cv <- rownames(coef_cv)[which(coef_cv != 0)]
cat("Selected lambda:", cv_lasso$lambda.min, "\n")

# ---- Choosing \(\lambda\) by Cross-Validation
cat("Number of selected covariates:", length(selected_cv) - 1, "\n")

# ---- Choosing \(\lambda\) by Cross-Validation
print(coef_cv[selected_cv, ])

# ---- Choosing \(\lambda\) by Cross-Validation
plot(cv_lasso)

# ---- Post-Lasso Estimation
# Extract selected variable names (excluding intercept)
selected_vars <- selected_cv[selected_cv != "(Intercept)"]

# Incorporate these into an OLS regression along with treat
fml_postlasso <- as.formula(
  paste("y ~ treat +", paste(selected_vars, collapse = " + "))
)
model_postlasso <- lm(fml_postlasso, data = psid)
coeftest(model_postlasso, vcov = vcovHC(model_postlasso, type = "HC1"))

# ---- Sensitivity to Tuning Choices
set.seed(161312)
cv_lasso2 <- cv.glmnet(X, y, alpha = 1, nfolds = 10)
cat("Selected lambda:", cv_lasso2$lambda.min, "\n")

# ---- Sensitivity to Tuning Choices
coef_cv2 <- coef(cv_lasso2, s = "lambda.min")
selected_cv2 <- rownames(coef_cv2)[which(coef_cv2 != 0)]
cat("Number of selected covariates:", length(selected_cv2) - 1, "\n")

# ---- Sensitivity to Tuning Choices
library(hdm)

# Plug-in Lasso
rlasso_fit <- rlasso(X, y)
selected_plugin <- names(rlasso_fit$coefficients)[rlasso_fit$coefficients != 0]
cat("Number of selected covariates (plug-in):", length(selected_plugin), "\n")

# ---- Sensitivity to Tuning Choices
# Collect selected variables for each specification
vars_seed1  <- selected_cv[selected_cv != "(Intercept)"]
vars_seed2  <- selected_cv2[selected_cv2 != "(Intercept)"]
vars_plugin <- selected_plugin

# Build comparison table
all_selected <- union(union(vars_seed1, vars_seed2), vars_plugin)
comparison <- data.frame(
  Variable = all_selected,
  CV_seed1 = as.integer(all_selected %in% vars_seed1),
  CV_seed2 = as.integer(all_selected %in% vars_seed2),
  Plugin   = as.integer(all_selected %in% vars_plugin)
)
print(comparison)

# ---- Ridge Regression
# Ridge regularization (with cross-validation penalties)
set.seed(1234)
cv_ridge <- cv.glmnet(X, y, alpha = 0, nfolds = 10)
print(cv_ridge)

# ---- Ridge Regression
ridge_path <- glmnet(X, y, alpha = 0)
plot(ridge_path, xvar = "lambda", label = FALSE, col = adjustcolor("red", alpha = 0.5))

# ---- Ridge Regression
set.seed(12131627)
alphas <- c(1, 0.75, 0.5, 0)

cv_results <- lapply(alphas, function(a) {
    cv_fit <- cv.glmnet(X, y, alpha = a, nfolds = 10)
    data.frame(
        alpha   = a,
        lambda  = cv_fit$lambda.min,
        min_mse = min(cv_fit$cvm),
        nonzero = sum(coef(cv_fit, s = "lambda.min") != 0) - 1
    )
})

comparison_fit <- do.call(rbind, cv_results)
print(comparison_fit)

# ---- Introduction
library(tidyverse)
library(haven)
library(glmnet)
library(DoubleML)
library(sandwich)
library(lmtest)
library(fastDummies)
library(stargazer)
library(mlr3)
library(mlr3learners)
library(fixest)

data <- read_csv("data/Belloni_et_al_2014.csv")

# ---- Introduction
data %>%
  filter(year >= 85, year <= 97) %>%
  select(starts_with("lpc")) %>%
  summary()

# ---- Introduction
# Drop DC and years not used
data <- data %>%
  filter(statenum != 9, year >= 85, year <= 97) %>%
  arrange(statenum, year) %>%
  mutate(trend = (year - 85) / 12)

# Rescale
data <- data %>%
  mutate(
    xxincome = xxincome / 100,
    xxpover  = xxpover  / 100,
    xxafdc15 = xxafdc15 / 10000,
    xxbeer   = xxbeer   / 100
  )

# Year dummies (drop one reference level)
year_dummies_df <- fastDummies::dummy_cols(
  data, select_columns = "year",
  remove_first_dummy = TRUE,
  remove_selected_columns = FALSE
)
tdums <- names(year_dummies_df)[grepl("^year_", names(year_dummies_df))]
data  <- bind_cols(data, year_dummies_df[tdums])

# Raw baseline controls
xx <- c("xxprison","xxpolice","xxunemp","xxincome","xxpover","xxafdc15","xxgunlaw","xxbeer")

# First differences
data <- data %>%
  group_by(statenum) %>%
  mutate(across(all_of(xx), ~ . - lag(.), .names = "D{.col}")) %>%
  ungroup()
Dxx <- paste0("D", xx)

# Squared differences
for (x in Dxx) data[[paste0(x,"2")]] <- data[[x]]^2
Dxx2 <- paste0(Dxx, "2")

# Difference interactions
DxxInt <- c()
for (ii in seq_along(Dxx)) {
  if (ii < length(Dxx)) {
    for (jj in (ii+1):length(Dxx)) {
      nm <- paste0(Dxx[ii], "X", Dxx[jj])
      data[[nm]] <- data[[Dxx[ii]]] * data[[Dxx[jj]]]
      DxxInt <- c(DxxInt, nm)
    }
  }
}

# Lags and squared lags
data <- data %>%
  group_by(statenum) %>%
  mutate(across(all_of(xx), ~ lag(.), .names = "L{.col}")) %>%
  ungroup()
Lxx  <- paste0("L", xx)
for (x in Lxx) data[[paste0(x,"2")]] <- data[[x]]^2
Lxx2 <- paste0(Lxx, "2")

# Means and squared means
data <- data %>%
  group_by(statenum) %>%
  mutate(across(all_of(xx), ~ mean(., na.rm = TRUE), .names = "M{.col}")) %>%
  ungroup()
Mxx  <- paste0("M", xx)
for (x in Mxx) data[[paste0(x,"2")]] <- data[[x]]^2
Mxx2 <- paste0(Mxx, "2")

# Initial levels and squared
data <- data %>%
  group_by(statenum) %>%
  mutate(across(all_of(xx), ~ first(.), .names = "{.col}0")) %>%
  ungroup()
xx0  <- paste0(xx, "0")
for (x in xx0) data[[paste0(x,"2")]] <- data[[x]]^2
xx02 <- paste0(xx0, "2")

# Initial differences and squared
data <- data %>%
  group_by(statenum) %>%
  mutate(across(all_of(Dxx), ~ nth(., 2), .names = "{.col}0")) %>%
  ungroup()
Dxx0  <- paste0(Dxx, "0")
for (x in Dxx0) data[[paste0(x,"2")]] <- data[[x]]^2
Dxx02 <- paste0(Dxx0, "2")

# Trend interactions for all inputs
biglist <- c(Dxx, Dxx2, DxxInt, Lxx, Lxx2, Mxx, Mxx2, xx0, xx02, Dxx0, Dxx02)
IntT <- c()
for (x in biglist) {
  data[[paste0(x,"Xt")]]  <- data[[x]] * data$trend
  data[[paste0(x,"Xt2")]] <- data[[x]] * data$trend^2
  IntT <- c(IntT, paste0(x,"Xt"), paste0(x,"Xt2"))
}
shared <- c(biglist, IntT)

# Crime-specific controls and outcome/treatment first differences
AllControls <- list()
for (name in c("viol","prop","murd")) {
  data <- data %>%
    group_by(statenum) %>%
    mutate(
      !!paste0("D", name)    := get(paste0("efa", name)) - lag(get(paste0("efa", name))),
      !!paste0(name, "0")    := first(get(paste0("efa", name))),
      !!paste0("D",name,"0") := nth(get(paste0("D", name)), 2)
    ) %>%
    ungroup() %>%
    mutate(
      !!paste0(name,"02")       := get(paste0(name,"0"))^2,
      !!paste0("D",name,"02")   := get(paste0("D",name,"0"))^2,
      !!paste0(name,"0Xt")      := get(paste0(name,"0"))      * trend,
      !!paste0(name,"0Xt2")     := get(paste0(name,"0"))      * trend^2,
      !!paste0(name,"02Xt")     := get(paste0(name,"02"))     * trend,
      !!paste0(name,"02Xt2")    := get(paste0(name,"02"))     * trend^2,
      !!paste0("D",name,"0Xt")  := get(paste0("D",name,"0"))  * trend,
      !!paste0("D",name,"0Xt2") := get(paste0("D",name,"0"))  * trend^2,
      !!paste0("D",name,"02Xt") := get(paste0("D",name,"02")) * trend,
      !!paste0("D",name,"02Xt2"):= get(paste0("D",name,"02")) * trend^2
    )

  crime_vars <- c(
    paste0(name,"0"),     paste0(name,"0Xt"),    paste0(name,"0Xt2"),
    paste0(name,"02"),    paste0(name,"02Xt"),   paste0(name,"02Xt2"),
    paste0("D",name,"0"), paste0("D",name,"0Xt"), paste0("D",name,"0Xt2"),
    paste0("D",name,"02"),paste0("D",name,"02Xt"),paste0("D",name,"02Xt2")
  )
  AllControls[[name]] <- c(crime_vars, shared)
}

AllViol <- AllControls[["viol"]]
AllProp <- AllControls[["prop"]]
AllMurd <- AllControls[["murd"]]

# Differenced outcomes
data <- data %>%
  group_by(statenum) %>%
  mutate(
    Dyviol = lpc_viol - lag(lpc_viol),
    Dyprop = lpc_prop - lag(lpc_prop),
    Dymurd = lpc_murd - lag(lpc_murd)
  ) %>%
  ungroup()

# Drop rows with missing key variables
data <- data %>%
  drop_na(Dyviol, Dviol, Dyprop, Dprop, Dymurd, Dmurd)

# Helper: pull named controls as a numeric matrix
get_controls_mat <- function(df, allvars) {
  df %>%
    select(all_of(allvars)) %>%
    mutate(across(everything(), as.numeric)) %>%
    as.matrix()
}

# Lasso learner for DoubleML (reused throughout)
lasso_learner <- lrn("regr.cv_glmnet", nfolds = 10, alpha = 1, maxit = 10000,
                     nlambda = 100, standardize = FALSE, intercept = TRUE,
                     thresh = 1e-7, lambda.min.ratio = 1e-3)

# ---- Introduction
# (a) No controls, year dummies only, clustered SE via feols
m_nodiff <- feols(Dyviol ~ Dviol | year, data = data, cluster = ~statenum)
print(m_nodiff)

# ---- Introduction
# (b) All controls — build data frame so vcovCL can find statenum
controls_mat_viol <- get_controls_mat(data, AllViol)
df_all <- data.frame(
  Dyviol = data$Dyviol,
  Dviol  = data$Dviol,
  yr     = factor(data$year),
  as.data.frame(controls_mat_viol)
)
m_all <- lm(Dyviol ~ ., data = df_all)
coeftest(m_all,
         vcov = vcovCL(m_all, cluster = data$statenum))["Dviol", , drop = FALSE]

# ---- Post Double Selection Lasso
library(hdm)

year_dummies      <- model.matrix(~ factor(year) - 1, data = data)[, -1]
controls_mat_viol <- get_controls_mat(data, AllViol)
X_full            <- cbind(year_dummies, controls_mat_viol)
pen_factor        <- c(rep(0, ncol(year_dummies)), rep(1, ncol(controls_mat_viol)))

get_selected <- function(rl_fit) {
  nms <- names(rl_fit$coefficients)[rl_fit$coefficients != 0]
  nms[nms != "(Intercept)"]
}

# Step 1: Plug-in Lasso for outcome (year dummies unpenalised)
rl_y  <- rlasso(X_full, data$Dyviol, post = FALSE,
                penalty = list(homoscedastic = FALSE),
                control = list(penalty.factor = pen_factor))
sel_y <- get_selected(rl_y)
# Keep only control variables (not year dummies) for the union
sel_y <- sel_y[sel_y %in% colnames(controls_mat_viol)]
cat("Controls selected for outcome:", length(sel_y), "\n")

# ---- Post Double Selection Lasso
# Step 2: Plug-in Lasso for treatment
rl_d  <- rlasso(X_full, data$Dviol, post = FALSE,
                penalty = list(homoscedastic = FALSE),
                control = list(penalty.factor = pen_factor))
sel_d <- get_selected(rl_d)
sel_d <- sel_d[sel_d %in% colnames(controls_mat_viol)]
cat("Controls selected for treatment:", length(sel_d), "\n")

# ---- Post Double Selection Lasso
# Step 3: Union + final OLS with year FEs
sel_union <- union(sel_y, sel_d)
cat("Union:", length(sel_union), "\n")

# ---- Post Double Selection Lasso
df_pds <- data.frame(
  Dyviol = data$Dyviol,
  treat  = as.numeric(data$Dviol),
  yr     = factor(data$year),
  controls_mat_viol[, sel_union, drop = FALSE]
)
m_pds <- lm(Dyviol ~ ., data = df_pds)

stargazer(m_pds,
          se        = list(sqrt(diag(vcovCL(m_pds, cluster = data$statenum)))),
          type      = "text",
          omit.stat = c("f","ser"),
          keep      = "treat")

# ---- Post Double Selection Lasso
# List all controls
X_with_years <- cbind(year_dummies, controls_mat_viol)

# I3: TRUE for year dummies (always include), FALSE for controls (penalised)
I3 <- c(rep(TRUE,  ncol(year_dummies)),
        rep(FALSE, ncol(controls_mat_viol)))

pds_viol <- rlassoEffect(
  x      = X_with_years,
  y      = as.numeric(data$Dyviol),
  d      = as.numeric(data$Dviol),
  method = "double selection",
  post   = FALSE,
  I3     = I3
)
summary(pds_viol)

# ---- Post Double Selection Lasso
# All selected variables (including forced year dummies)
sel_all <- colnames(X_with_years)[pds_viol$selection.index]

# Just the control variables selected (excluding year dummies)
sel_controls <- sel_all[!grepl("^factor", sel_all)]

cat("Total selected:", length(sel_all), "\n")

# ---- Post Double Selection Lasso
cat("Year dummies selected:", sum(grepl("^factor", sel_all)), "\n")

# ---- Post Double Selection Lasso
cat("Controls selected:", length(sel_controls), "\n")

# ---- Double-Debiased Machine Learning
set.seed(121316)
n      <- nrow(data)
folds  <- sample(rep(1:10, length.out = n))

year_dummies      <- model.matrix(~ factor(year) - 1, data = data)[, -1]
controls_mat_viol <- get_controls_mat(data, AllViol)
X_with_years      <- cbind(year_dummies, controls_mat_viol)
I3 <- c(rep(TRUE,  ncol(year_dummies)),
        rep(FALSE, ncol(controls_mat_viol)))
pen_factor <- as.numeric(!I3)

Ytilde <- numeric(n)
Dtilde <- numeric(n)

for (fold in 1:10) {
  train <- folds != fold
  test  <- folds == fold

  X_train <- X_with_years[train, ]
  X_test  <- X_with_years[test,  ]

  # Outcome model on training fold
  rl_y <- rlasso(X_train, data$Dyviol[train], post = FALSE,
                 control = list(penalty.factor = pen_factor))
  sel_y <- which(rl_y$index)
  if (length(sel_y) > 0) {
    m_y      <- lm(data$Dyviol[train] ~ X_train[, sel_y])
    Ytilde[test] <- data$Dyviol[test] -
                    cbind(1, X_test[, sel_y]) %*% coef(m_y)
  } else {
    Ytilde[test] <- data$Dyviol[test] - mean(data$Dyviol[train])
  }

  # Treatment model on training fold
  rl_d <- rlasso(X_train, data$Dviol[train], post = FALSE,
                 control = list(penalty.factor = pen_factor))
  sel_d <- which(rl_d$index)
  if (length(sel_d) > 0) {
    m_d      <- lm(data$Dviol[train] ~ X_train[, sel_d])
    Dtilde[test] <- data$Dviol[test] -
                    cbind(1, X_test[, sel_d]) %*% coef(m_d)
  } else {
    Dtilde[test] <- data$Dviol[test] - mean(data$Dviol[train])
  }
}

# ---- Double-Debiased Machine Learning
# Final DDML estimate
m_ddml <- lm(Ytilde ~ Dtilde)
coeftest(m_ddml, vcov = vcovCL(m_ddml, cluster = data$statenum))

# ---- Double-Debiased Machine Learning
set.seed(1213)

data2 <- data %>% drop_na(all_of(AllViol))
data2$Dyviol2 <- feols(Dyviol ~ 0 | year, data = data2)$residuals
data2$Dviol2  <- feols(Dviol  ~ 0 | year, data = data2)$residuals

dml_data <- DoubleMLData$new(
  data   = as.data.frame(data2),
  y_col  = "Dyviol2",
  d_cols = "Dviol2",
  x_cols = AllViol
)

lasso_learner <- lrn("regr.cv_glmnet", nfolds = 10, alpha = 1)
dml <- DoubleMLPLR$new(
  data    = dml_data,
  ml_l    = lasso_learner$clone(),
  ml_m    = lasso_learner$clone(),
  n_folds = 10,
  score   = "partialling out"
)
dml$fit()

# ---- Double-Debiased Machine Learning
print(dml$summary())

# ---- Bringing things together
set.seed(1213)

crimes  <- c("viol","prop","murd")
AllCtrl <- list(viol = AllViol, prop = AllProp, murd = AllMurd)

lasso_learner <- lrn("regr.cv_glmnet", nfolds = 10, alpha = 1)

results <- data.frame(
  crime        = crimes,
  no_controls  = NA_real_,
  all_controls = NA_real_,
  post_double  = NA_real_,
  ddml         = NA_real_
)

for (i in seq_along(crimes)) {
  crime <- crimes[i]
  Dy    <- as.numeric(data[[paste0("Dy", crime)]])
  D     <- as.numeric(data[[paste0("D",  crime)]])
  Xmat  <- get_controls_mat(data, AllCtrl[[crime]])

  year_dummies <- model.matrix(~ factor(year) - 1, data = data)[, -1]
  X_with_years <- cbind(year_dummies, Xmat)
  I3           <- c(rep(TRUE,  ncol(year_dummies)),
                    rep(FALSE, ncol(Xmat)))

  # (a) No controls via feols
  m_a <- feols(as.formula(paste0("Dy",crime," ~ D",crime," | year")),
               data = data, cluster = ~statenum)
  results$no_controls[i] <- coef(m_a)[paste0("D",crime)]

  # (b) All controls
  df_b <- data.frame(Dy=Dy, D=D, yr=factor(data$year), as.data.frame(Xmat))
  m_b  <- lm(Dy ~ ., data = df_b)
  results$all_controls[i] <- coeftest(
    m_b, vcov = vcovCL(m_b, cluster = data$statenum))["D", "Estimate"]

  # (c) Post-double selection via rlassoEffect
  pds <- rlassoEffect(
    x      = X_with_years,
    y      = Dy,
    d      = D,
    method = "double selection",
    post   = FALSE,
    I3     = I3
  )
  results$post_double[i] <- pds$coefficients

  # (d) DDML via DoubleML with cv_glmnet
  data2_i <- data %>% drop_na(all_of(AllCtrl[[crime]]))
  data2_i[[paste0("Dy",crime,"2")]] <- feols(
    as.formula(paste0("Dy",crime," ~ 0 | year")), data=data2_i)$residuals
  data2_i[[paste0("D",crime,"2")]]  <- feols(
    as.formula(paste0("D",crime,"  ~ 0 | year")), data=data2_i)$residuals

  dml_i <- DoubleMLData$new(
    data   = as.data.frame(data2_i),
    y_col  = paste0("Dy",crime,"2"),
    d_cols = paste0("D", crime,"2"),
    x_cols = AllCtrl[[crime]]
  )
  m_d <- DoubleMLPLR$new(
    dml_i,
    ml_l    = lasso_learner$clone(),
    ml_m    = lasso_learner$clone(),
    n_folds = 10,
    score   = "partialling out"
  )
  m_d$fit()
  results$ddml[i] <- m_d$coef[1]
}

# ---- Bringing things together
print(round(results[, -1], 3))

# ---- Code Call-out 9.4: Causal Forests with an RCT
library(haven)
library(dplyr)
library(ggplot2)
library(grf)
library(sandwich)
library(lmtest)

data <- read_dta("data/Oreopoulos_2011.dta")

# Strip Stata labels so all columns are plain numeric vectors
data <- haven::zap_labels(data)

cat("Number of resumes:", nrow(data), "\n")

# ---- Code Call-out 9.4: Causal Forests with an RCT
table(data$canadian_name)

# ---- Code Call-out 9.4: Causal Forests with an RCT
data <- data %>%
  mutate(
    Y = as.numeric(callback) * 100,
    D = as.integer(canadian_name)
  )

X_vars <- c("female","ba_quality","extracurricular_skills","language_skills",
            "ma","same_exp","exp_highquality","reference","accreditation","legal")

# All observations/covariates must be plain numeric vectors for grf
Y <- as.numeric(data$Y)
D <- as.integer(data$D)
X <- apply(as.matrix(data[, X_vars]), 2, as.numeric)

# ---- Code Call-out 9.4: Causal Forests with an RCT
m_ols <- lm(Y ~ D + X)
coeftest(m_ols, vcov = vcovHC(m_ols, type = "HC1"))

# ---- Code Call-out 9.4: Causal Forests with an RCT
data <- data %>%
  mutate(
    D_female = as.numeric(female) * D,
    D_ba     = as.numeric(ba_quality) * D
  )

m_interact <- lm(
  Y ~ D + D_female + D_ba + female + ba_quality +
      extracurricular_skills + language_skills + ma + same_exp +
      exp_highquality + reference + accreditation + legal,
  data = data
)
coeftest(m_interact, vcov = vcovHC(m_interact, type = "HC1"))

# ---- Code Call-out 9.4: Causal Forests with an RCT
set.seed(123)

cf <- causal_forest(
  X         = X,
  Y         = Y,
  W         = D,
  num.trees = 2000,
  honesty   = TRUE,
  seed      = 123
)

# Average treatment effect
ate <- average_treatment_effect(cf)

# ---- Code Call-out 9.4: Causal Forests with an RCT
tau_pred <- predict(cf, estimate.variance = TRUE)
tau_hat  <- tau_pred$predictions
tau_se   <- sqrt(tau_pred$variance.estimates)

tau_df <- data.frame(
  tau_hat  = tau_hat,
  tau_se   = tau_se,
  ci_lower = tau_hat - 1.96 * tau_se,
  ci_upper = tau_hat + 1.96 * tau_se,
  ba_quality = as.numeric(data$ba_quality)
)

ate_val <- mean(tau_hat)

ggplot(tau_df, aes(x = tau_hat)) +
  geom_histogram(bins = 30, fill = "lightblue", colour = "navy", alpha = 0.8) +
  geom_vline(xintercept = ate_val, colour = "red", linetype = "dashed",
             linewidth = 1, label = paste0("ATE = ", round(ate_val, 2))) +
  labs(x = "Estimated Treatment Effect (percentage points)", y = "Frequency") +
  theme_minimal()

# ---- Code Call-out 9.4: Causal Forests with an RCT
tau_df %>%
  arrange(tau_hat) %>%
  mutate(idx = row_number()) %>%
  ggplot(aes(x = idx, y = tau_hat)) +
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper),
                colour = "tomato", alpha = 0.08, linewidth = 0.3) +
  geom_point(colour = "navy", size = 0.4, shape = 1) +
  geom_hline(yintercept = 0, linetype = "dashed", colour = "black") +
  labs(
    x = "Data Point Index (Ordered by Effect Size)",
    y = expression(Delta ~ "Callback Rate")
  ) +
  theme_minimal()

# ---- Code Call-out 9.4: Causal Forests with an RCT
gate_ba0 <- mean(tau_hat[data$ba_quality == 0])
gate_ba1 <- mean(tau_hat[data$ba_quality == 1])
cat("GATE (Low BA quality):", round(gate_ba0, 3), "\n")

# ---- Code Call-out 9.4: Causal Forests with an RCT
cat("GATE (High BA quality):", round(gate_ba1, 3), "\n")

# ---- Code Call-out 9.4: Causal Forests with an RCT
ggplot(tau_df, aes(x = tau_hat, fill = factor(ba_quality))) +
  geom_histogram(bins = 30, alpha = 0.5, colour = "black",
                 position = "identity", linewidth = 0.2) +
  scale_fill_manual(values = c("0" = "blue", "1" = "red"),
                    labels = c("Low BA Quality", "High BA Quality")) +
  labs(x = "Treatment Effect (percentage points)", y = "Frequency", fill = NULL) +
  theme_minimal() +
  theme(legend.position = c(0.15, 0.85))

# ---- Variable Importance
vi <- variable_importance(cf)

vi_df <- data.frame(
  Variable   = X_vars,
  Importance = as.numeric(vi)
) %>% arrange(desc(Importance))

ggplot(vi_df, aes(x = reorder(Variable, Importance), y = Importance)) +
  geom_col(fill = "steelblue") +
  coord_flip() +
  labs(x = NULL, y = "Variable Importance") +
  theme_minimal()

# ---- SHAP Values
library(fastshap)

# ---- SHAP Values
# 1. SHAP values via fastshap
pred_fun <- function(object, newdata) {
  predict(object, as.matrix(newdata))$predictions
}

shap_out <- explain(
  object        = cf,
  feature_names = X_vars,
  X             = as.data.frame(X),
  pred_wrapper  = pred_fun,
  nsim          = 100
)

# 2. Convert to long format
shap_df   <- as.data.frame(shap_out)
X_df      <- as.data.frame(X) %>% setNames(X_vars)

shap_long <- shap_df %>%
  tidyr::pivot_longer(everything(), names_to = "Variable", values_to = "SHAP") %>%
  bind_cols(
    X_df %>%
      tidyr::pivot_longer(everything(), names_to = "Variable2", values_to = "Value") %>%
      select(Value)
  )

# 3. Order by mean |SHAP|
mean_abs <- shap_long %>%
  group_by(Variable) %>%
  summarise(mean_abs = mean(abs(SHAP)), .groups = "drop") %>%
  arrange(desc(mean_abs))

shap_long$Variable <- factor(shap_long$Variable, levels = rev(mean_abs$Variable))

# 4. Plot
ggplot(shap_long, aes(x = SHAP, y = Variable, colour = Value)) +
  geom_jitter(height = 0.2, size = 0.5, alpha = 0.4) +
  scale_colour_gradient(low = "blue", high = "red") +
  geom_vline(xintercept = 0, linetype = "dashed") +
  labs(x = "SHAP Value", y = NULL, colour = "Feature\nValue") +
  theme_minimal()
