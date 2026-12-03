# ---- Estimating QTEs with Experimental Interventions
library(haven)
library(dplyr)
library(ggplot2)
library(quantreg)

df <- read_dta("data/Dehejia_Wahba_2002.dta")

# Describe data structure
glimpse(df)

# ---- Estimating QTEs with Experimental Interventions
summary(df$re78)

# ---- Estimating QTEs with Experimental Interventions
table(df$treat)

# ---- Estimating QTEs with Experimental Interventions
# Group means
df %>% group_by(treat) %>%
  summarise(mean_re78 = mean(re78, na.rm = TRUE),
            n         = n())

# ---- Estimating QTEs with Experimental Interventions
# Keep Dehejia-Wahba experimental sample
df <- df %>% filter(data_id == "Dehejia-Wahba Sample")

# ---- Estimating QTEs with Experimental Interventions
# Kernel density plot
ggplot(df, aes(x = re78, colour = factor(treat))) +
  geom_density(linewidth = 1.2) +
  scale_colour_manual(values = c("red","blue"),
                      labels = c("Control","Treated")) +
  labs(x = "re78", colour = "Group") +
  theme_minimal()

# ---- Estimating QTEs with Experimental Interventions
q80_treated <- quantile(df$re78[df$treat == 1], 0.80)
q80_control <- quantile(df$re78[df$treat == 0], 0.80)
cat("QTE(0.8) =", q80_treated - q80_control, "\n")

# ---- Estimating QTEs with Experimental Interventions
quantiles <- c(0.25, 0.5, 0.75)

for (q in quantiles) {
  qt <- quantile(df$re78[df$treat == 1], q, na.rm = TRUE)
  qc <- quantile(df$re78[df$treat == 0], q, na.rm = TRUE)
  cat(sprintf("QTE at quantile %.2f = %.2f\n", q, qt - qc))
}

# ---- Estimating QTEs with Experimental Interventions
mean_treated <- mean(df$re78[df$treat == 1], na.rm = TRUE)
mean_control <- mean(df$re78[df$treat == 0], na.rm = TRUE)
cat("Mean Treated =", mean_treated, "\n")

# ---- Estimating QTEs with Experimental Interventions
cat("Mean Control =", mean_control, "\n")

# ---- Estimating QTEs with Experimental Interventions
cat("ATE =", mean_treated - mean_control, "\n")

# ---- Estimating QTEs with Experimental Interventions
centiles  <- 1:99
FY1       <- quantile(df$re78[df$treat == 1], centiles / 100)
FY0       <- quantile(df$re78[df$treat == 0], centiles / 100)
diff_cdf  <- FY1 - FY0

cdf_df <- data.frame(quantile = centiles, FY1 = FY1, FY0 = FY0, diff = diff_cdf)

ggplot(cdf_df) +
  geom_line(aes(x = FY1, y = quantile, colour = "Treated"), linewidth = 1) +
  geom_line(aes(x = FY0, y = quantile, colour = "Control"),
            linewidth = 1, linetype = "dashed") +
  scale_colour_manual(values = c("Treated" = "blue", "Control" = "red")) +
  labs(x = "Earnings in 1978", y = "Quantile", colour = NULL) +
  theme_minimal()

# ---- Estimating QTEs with Experimental Interventions
ggplot(cdf_df, aes(x = quantile, y = diff)) +
  geom_line(linewidth = 1) +
  labs(x = "Quantile", y = "QTE") +
  theme_minimal()

# ---- Estimating QTEs with Experimental Interventions
df <- read_dta("data/Dehejia_Wahba_2002.dta")
df <- df %>% filter(data_id == "Dehejia-Wahba Sample")

qreg_80 <- rq(re78 ~ treat, data = df, tau = 0.8)

summary(qreg_80)

# ---- Estimating QTEs with Experimental Interventions
# Sort and drop one observation (with re78 = 0)
df_drop <- df %>% arrange(treat, re78) %>% slice(-1)

for (p in c(0.25, 0.50, 0.70)) {
  qreg_p <- rq(re78 ~ treat, data = df_drop, tau = p)
  cat(sprintf("\n--- Quantile %.2f ---\n", p))
  print(summary(qreg_p, se = "boot", R = 200)$coefficients)

  q1 <- quantile(df_drop$re78[df_drop$treat == 1], p)
  q0 <- quantile(df_drop$re78[df_drop$treat == 0], p)
  cat(sprintf("Direct: treated = %.4f, control = %.4f, effect = %.4f\n",
              q1, q0, q1 - q0))
}

# ---- Estimating QTEs and QTTs with non-Experimental Interventions
df <- read_dta("data/Dehejia_Wahba_2002.dta")
df <- df %>% filter(data_id == "CPS1" | treat == 1)

df <- df %>%
  mutate(
    age2    = age * age,
    age3    = age * age * age,
    educ2   = education * education,
    u74     = as.integer(re74 == 0),
    u75     = as.integer(re75 == 0),
    edure74 = education * re74
  )

xvars <- c("age","age2","age3","education","educ2","black","hispanic",
           "married","re74","re75","u74","u75","edure74")

# ---- Conditional QTEs
fml <- as.formula(paste("re78 ~ treat +", paste(xvars, collapse = " + ")))

# Simultaneous quantile regression at four quantiles (equivalent to Stata's sqreg)
taus <- c(0.25, 0.50, 0.75, 0.80)
sqreg_fit <- rq(fml, data = df, tau = taus)
summary(sqreg_fit, se = "boot", R = 100)

# ---- Conditional QTEs
qte_cond <- data.frame(
  quantile = numeric(),
  qte      = numeric(),
  qte_se   = numeric()
)

for (q in 20:95) {
  tau <- q / 100
  fit <- rq(fml, data = df, tau = tau)
  s   <- summary(fit, se = "boot", R = 100)$coefficients
  qte_cond <- rbind(qte_cond, data.frame(
    quantile = tau,
    qte      = s["treat", "Value"],
    qte_se   = s["treat", "Std. Error"]
  ))
}

# ---- Conditional QTEs
qte_cond <- qte_cond %>%
  mutate(
    qte_upper = qte + qnorm(0.975) * qte_se,
    qte_lower = qte + qnorm(0.025) * qte_se
  )

ggplot(qte_cond, aes(x = quantile, y = qte)) +
  geom_line(linewidth = 0.8) +
  geom_line(aes(y = qte_upper), linetype = "dashed") +
  geom_line(aes(y = qte_lower), linetype = "dashed") +
  labs(x = "Quantile", y = "Earnings in 1978") +
  scale_x_continuous(breaks = seq(0.2, 1, 0.1),
                     labels = sprintf("%.1f", seq(0.2, 1, 0.1))) +
  theme_minimal()

# ---- Unconditional QTEs
# Estimate propensity score via logit
ps_fml  <- as.formula(paste("treat ~", paste(xvars, collapse = " + ")))
ps_fit  <- glm(ps_fml, data = df, family = binomial("logit"))
df$pscore <- predict(ps_fit, type = "response")

# Define Weighting function
firpo_qte <- function(data, tau, trim = 0.001) {
  d   <- data %>% filter(pscore >= trim & pscore <= 1 - trim)
  y   <- d$re78
  ps  <- d$pscore
  tr  <- d$treat
  n   <- length(y)

  w   <- (tr - ps) / (ps * (1 - ps))
  w   <- w - mean(w)
  Pc  <- mean(tr * w)

  ord   <- order(y)
  y_s   <- y[ord]
  tr_s  <- tr[ord]
  w_s   <- w[ord]

  temp1 <- cumsum(tr_s * w_s)       / Pc / n
  temp0 <- cumsum((tr_s - 1) * w_s) / Pc / n

  ys    <- sort(unique(y))
  dist1 <- sapply(ys, function(yv) temp1[max(which(y_s <= yv))])
  dist0 <- sapply(ys, function(yv) temp0[max(which(y_s <= yv))])

  q1 <- ys[max(1, sum(dist1 <= tau))]
  q0 <- ys[max(1, sum(dist0 <= tau))]
  q1 - q0
}

cat("Unconditional QTEs (Firpo 2007, default trimming):\n")

# ---- Unconditional QTEs
for (tau in c(0.25, 0.50, 0.75, 0.80)) {
  cat(sprintf("tau = %.2f: coef = %.4f\n", tau,
              firpo_qte(df, tau)))
}

# ---- Unconditional QTEs
cat("\nUnconditional QTEs (no trimming):\n")

# ---- Unconditional QTEs
for (tau in c(0.25, 0.50, 0.75, 0.80)) {
  cat(sprintf("tau = %.2f: coef = %.4f\n", tau,
              firpo_qte(df, tau, trim = 0)))
}

# ---- Unconditional QTEs
# With more trimming
cat("\nUnconditional QTEs (trim at 0.05, 0.95):\n")

# ---- Unconditional QTEs
for (tau in c(0.25, 0.50, 0.75, 0.80)) {
  cat(sprintf("tau = %.2f: coef = %.4f\n", tau,
              firpo_qte(df, tau, trim = 0.05)))
}

# ---- Confirming Discontinuities in Treatment Eligibility
library(haven)
library(dplyr)

# Load data
data <- read_dta("data/LondonoVelez_et_al_2020.dta")

data <- data %>%
  filter(icfes_per == 20142,
         eligible_saber11 == 1)

# ---- Confirming Discontinuities in Treatment Eligibility
library(ggplot2)

data <- data %>%
  filter(abs(running_sisben) < 50) %>%
  mutate(cut_int = floor(running_sisben / 2) * 2)

#Create bins
bin_means <- data %>%
  group_by(cut_int) %>%
  summarise(bin     = mean(beneficiary_spp, na.rm = TRUE),
            .groups = "drop") %>%
  mutate(midpoint = cut_int + 1)

ggplot(data, aes(x = running_sisben, y = beneficiary_spp)) +
  geom_smooth(data = filter(data, running_sisben <  0),
              method = "lm", se = TRUE,
              colour = "red", fill = "grey70", alpha = 0.5) +
  geom_smooth(data = filter(data, running_sisben >= 0),
              method = "lm", se = TRUE,
              colour = "red", fill = "grey70", alpha = 0.5) +
  geom_point(data = bin_means, aes(x = midpoint, y = bin),
             colour = "black", size = 3, shape = 1) +
  labs(x = "Distance to eligibility threshold",
       y = "Proportion beneficiaries") +
  scale_y_continuous(labels = scales::label_number(accuracy = 0.1)) +
  theme_minimal()

# ---- Visualising Multiple Treatment Cut-offs
library(patchwork)

plot_cutoff <- function(df, area, cutoff, title_label) {
  d <- df %>%
    filter(sisben_area == area) %>%
    mutate(cut_int = floor(sisben_score / 2) * 2)

  bins <- d %>%
    group_by(cut_int) %>%
    summarise(bin = mean(beneficiary_spp, na.rm = TRUE), .groups = "drop")
  
  bins$midpoint <- bins$cut_int + 1

  ggplot(d, aes(x = sisben_score, y = beneficiary_spp)) +
    geom_smooth(data = filter(d, sisben_score <  cutoff),
                method = "lm", se = TRUE,
                colour = "red", fill = "grey70", alpha = 0.5) +
    geom_smooth(data = filter(d, sisben_score >= cutoff),
                method = "lm", se = TRUE,
                colour = "red", fill = "grey70", alpha = 0.5) +
    geom_point(data = bins, aes(x = midpoint, y = bin),
               colour = "black", size = 1) +
    geom_vline(xintercept = cutoff, colour = "red") +
    labs(title = title_label, y = "SPP Beneficiary", x = "sisben_score") +
    scale_y_continuous(labels = scales::label_number(accuracy = 0.01)) +
    theme_minimal() +
    theme(legend.position = "none")
}

plot_cutoff(data, area = 3, cutoff = 40.75, title_label = "Rural") +
plot_cutoff(data, area = 1, cutoff = 57.21, title_label = "Metropolitan")

# ---- Visualising Multiple Treatment Cut-offs
library(KernSmooth)

data <- data %>%
  mutate(
    round1 = ifelse(sisben_area == 1, floor(running_sisben / 2), NA_integer_),
    round3 = ifelse(sisben_area == 3, floor(running_sisben / 2), NA_integer_)
  ) %>%
  group_by(round1, round3, sisben_area) %>%
  mutate(n = row_number(), bin_group = mean(spadies_any, na.rm = TRUE)) %>%
  ungroup()

# Helper function to generate local polynomial fit (local linear, Epanechnikov, bwidth=10)
lp_df <- function(df, bw = 10) {
  keep <- complete.cases(df$sisben_score, df$spadies_any)
  if (!any(keep)) return(tibble(x = numeric(0), y = numeric(0)))
  lp <- locpoly(df$sisben_score[keep], df$spadies_any[keep],
                bandwidth = bw, degree = 1, kernel = "epanechnikov",
                gridsize = 200, range.x = range(df$sisben_score[keep]))
  tibble(x = lp$x, y = lp$y)
}

fit_low_left   <- lp_df(filter(data, sisben_area == 3, running_sisben < 0))
fit_low_right  <- lp_df(filter(data, sisben_area == 3, running_sisben >= 0))
fit_high_left  <- lp_df(filter(data, sisben_area == 1, running_sisben < 0))
fit_high_right <- lp_df(filter(data, sisben_area == 1, running_sisben >= 0))

ggplot() +
  geom_point(data = filter(data, n == 1, sisben_area == 1),
             aes(x = sisben_score, y = bin_group, shape = "High cut-off", color = "High cut-off"),
             size = 3) +
  geom_point(data = filter(data, n == 1, sisben_area == 3),
             aes(x = sisben_score, y = bin_group, shape = "Low cut-off", color = "Low cut-off"),
             size = 3) +
  geom_line(data = fit_low_left,  aes(x, y, linetype = "Fit (low)",  color = "Low cut-off"), linewidth = 0.8) +
  geom_line(data = fit_low_right, aes(x, y, linetype = "Fit (low)",  color = "Low cut-off"), linewidth = 0.8) +
  geom_line(data = fit_high_left, aes(x, y, linetype = "Fit (high)", color = "High cut-off"), linewidth = 0.8) +
  geom_line(data = fit_high_right,aes(x, y, linetype = "Fit (high)", color = "High cut-off"), linewidth = 1.2) +
  scale_shape_manual(name = NULL, values = c("High cut-off" = 1, "Low cut-off" = 0)) + # 1 círculo hueco, 0 cuadrado hueco
  scale_color_manual(name = NULL, values = c("High cut-off" = "navy", "Low cut-off" = "red")) +
  scale_linetype_manual(name = NULL, values = c("Fit (low)" = "dashed", "Fit (high)" = "longdash")) +
  labs(x = "SISBEN wealth index", y = "Studying any tertiary education") +
  theme_minimal() +
  theme(legend.position = "bottom")

# ---- Extrapolating Treatment Effects Away from the Cut-off
library(nprobust)

# Low cut-off (Rural) - left of 40.75
c0 <- 40.75
res0 <- lprobust(y = data$spadies_any[data$sisben_area == 3 & data$sisben_score < 40.75],
                 x = data$sisben_score[data$sisben_area == 3 & data$sisben_score < 40.75],
                 eval = c0)
mu_0_l_l <- res0$Estimate[1, 5]
v_0_l_l  <- (res0$Estimate[1, 8])^2

# Low cut-off (Rural) - right of 40.75
c1 <- 50
res1 <- lprobust(y = data$spadies_any[data$sisben_area == 3 & data$sisben_score >= 40.75],
                 x = data$sisben_score[data$sisben_area == 3 & data$sisben_score >= 40.75],
                 eval = c1)
mu_1_l_x <- res1$Estimate[1, 5]
v_1_l_x  <- (res1$Estimate[1, 8])^2

# High cut-off (Metropolitan) - left of 57.21
c2 <- c(40.75, 50)
res2 <- lprobust(y = data$spadies_any[data$sisben_area == 1 & data$sisben_score < 57.21],
                 x = data$sisben_score[data$sisben_area == 1 & data$sisben_score < 57.21],
                 eval = c2,
                 covgrid = TRUE, bwselect = "mse-dpi")
mu_0_h_l <- res2$Estimate[1, 5]
mu_0_h_x <- res2$Estimate[2, 5]
v_0_h_l  <- (res2$Estimate[1, 8])^2
v_0_h_x  <- (res2$Estimate[2, 8])^2
cov      <- res2$cov.rb[2, 1]

# Effect and variance
effect   <- mu_1_l_x - (mu_0_h_x + mu_0_l_l - mu_0_h_l)
variance <- v_0_l_l + v_1_l_x + v_0_h_l + v_0_h_x - 2 * cov

cat("Effect at 50 is:", effect, "\n")

# ---- Extrapolating Treatment Effects Away from the Cut-off
cat("Variance at 50 is:", variance, "\n")

# ---- Extrapolating Treatment Effects Away from the Cut-off
# Grid of evaluation points
grid_vals <- seq(41, 57.2, by = 0.8)

results <- data.frame(
  runvar = numeric(),
  estimate = numeric(),
  std_error = numeric()
)

for (num in grid_vals) {
  
  # Left of 40.75 (rural)
  res1 <- lprobust(y = data$spadies_any[data$sisben_area == 3 & data$sisben_score < 40.75],
                   x = data$sisben_score[data$sisben_area == 3 & data$sisben_score < 40.75],
                   eval = 40.75)
  b1 <- res1$Estimate[1, 5]
  v1 <- (res1$Estimate[1, 8])^2
  
  # Right of 40.75 (rural)
  res2 <- lprobust(y = data$spadies_any[data$sisben_area == 3 & data$sisben_score >= 40.75],
                   x = data$sisben_score[data$sisben_area == 3 & data$sisben_score >= 40.75],
                   eval = num)
  b2 <- res2$Estimate[1, 5]
  v2 <- (res2$Estimate[1, 8])^2
  
  # High cut-off (metro) left and right
  res3 <- lprobust(y = data$spadies_any[data$sisben_area == 1 & data$sisben_score < 57.21],
                   x = data$sisben_score[data$sisben_area == 1 & data$sisben_score < 57.21],
                   eval = c(num, num),
                   covgrid = TRUE, bwselect = "mse-dpi")
  b3 <- res3$Estimate[1, 5]
  b4 <- res3$Estimate[2, 5]
  v3 <- (res3$Estimate[1, 8])^2
  v4 <- (res3$Estimate[2, 8])^2
  cov <- res3$cov.rb[2, 1]
  
  effect   <- (b2 - b4) - (b1 - b3)
  variance <- v1 + v2 + v3 + v4 - 2 * cov
  
  results <- rbind(results, data.frame(
    runvar = num,
    estimate = effect,
    std_error = sqrt(variance)
  ))
}

# Confidence intervals
results <- results %>%
  mutate(
    LB = estimate + qnorm(0.025) * std_error,
    UB = estimate + qnorm(0.975) * std_error
  )
print(results)

# ---- Extrapolating Treatment Effects Away from the Cut-off
# Plot
ggplot(results, aes(x = runvar, y = estimate)) +
  geom_ribbon(aes(ymin = LB, ymax = UB), fill = "grey50", alpha = 0.3) +
  geom_point(color = "red") +
  labs(y = "Extrapolated ATT", x = "Running variable") +
  scale_y_continuous(labels = scales::label_number(format = "%03.1f")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  theme_minimal() +
  theme(legend.position = "bottom")

# ---- Code Call-out 8.3: Marginal Treatment Effects
library(tidyverse)
library(haven)
library(caret)
library(dplyr)
library(ggplot2)
library(patchwork)


data <- read_dta("data/Carneiro_et_al_2017.dta")

X <- c("age", "age2",
  "r_protest", "r_cathol", "r_other",
  "elem_f", "jsec_f", "edumiss_f",
  "elem_m", "jsec_m", "edumiss_m",
  "rural", "kmsd",

  # provinces
  "prov_NSUM", "prov_WSUM", "prov_SSUM", "prov_LAMP",
  "prov_JAKA", "prov_CJAV", "prov_YOGI", "prov_EJAV",
  "prov_BALI", "prov_WNUSA", "prov_SKALI", "prov_SSUL"
)

INT_vars <- grep("^INT_", names(data), value = TRUE)

vars_all <- c("learnhr00", "dschool", "kmsmp", X, INT_vars)

data_sample <- data %>%
  mutate(
    touse = if_else(
      if_all(all_of(vars_all), ~ !is.na(.)),
      1, 0
    )
  ) %>%
  filter(touse == 1)

# ---- Propensity Score Estimation and Common Support
form_ps <- as.formula(
  paste("dschool ~", paste(c("kmsmp", INT_vars, X), collapse = " + "))
)

logit_ps <- glm(form_ps, data = data_sample, family = binomial(link = "logit"))

data_sample$ps_manual <- predict(logit_ps, type = "response")

# ---- Propensity Score Estimation and Common Support
psvar <- "ps_manual"

p0 <- data_sample %>% 
  filter(dschool == 0, !is.na(.data[[psvar]])) %>%
  ggplot(aes(x = .data[[psvar]], y = after_stat(..count..) / sum(..count..))) +
  geom_histogram(bins = 30, fill = "skyblue3", color = "black") +
  labs(x = "less than upper secondary", y = "") +
  scale_y_continuous(limits = c(0, 0.10)) +
  scale_x_continuous(breaks = seq(0, 1, 0.2))

p1 <- data_sample %>% 
  filter(dschool == 1, !is.na(.data[[psvar]])) %>%
  ggplot(aes(x = .data[[psvar]], y = after_stat(..count..) / sum(..count..))) +
  geom_histogram(bins = 30, fill = "skyblue3", color = "black") +
  labs(x = "upper secondary", y = "") +
  scale_y_continuous(limits = c(0, 0.10)) +
  scale_x_continuous(breaks = seq(0, 1, 0.2))

p0 | p1

# ---- Propensity Score Estimation and Common Support
form_outcome <- as.formula(
  paste("learnhr00", "~", paste(X, collapse = " + "))
)

fit1 <- lm(form_outcome, data = data_sample, subset = (dschool == 1))
fit0 <- lm(form_outcome, data = data_sample, subset = (dschool == 0))

delta1_hat <- coef(fit1)
delta0_hat <- coef(fit0)

delta_diff <- delta1_hat - delta0_hat

X_mat <- model.matrix(form_outcome, data = data_sample)

data_sample$index_X <- as.numeric(X_mat %*% delta_diff)

# ---- Propensity Score Estimation and Common Support
library(MASS)    
library(plotly)  

kde <- kde2d(
  x = data_sample$index_X ,
  y = data_sample$ps_manual,
  n = 50,              
  lims = c(range(data_sample$index_X), 0, 1)  
)

z_joint <- kde$z   
row_sums <- rowSums(z_joint)
row_sums[row_sums == 0] <- NA        
z_cond <- sweep(z_joint, 1, row_sums, FUN = "/")

# ---- Propensity Score Estimation and Common Support
library(plotly)

fig <- plot_ly(
  x = kde$x,              
  y = kde$y,             
  z = ~t(z_cond),         #
  type = "surface"
) %>%
  layout(
    title = "Support of P conditional on X index",
    scene = list(
      xaxis = list(title = "X(δ1 - δ0) index"),
      yaxis = list(title = "P (propensity score)"),
      zaxis = list(title = "f(P | X)")
    )
  )

fig

# ---- Propensity Score Estimation and Common Support
CS_min <- max(
  min(data_sample$ps_manual[data_sample$dschool == 1]),
  min(data_sample$ps_manual[data_sample$dschool == 0])
)

CS_max <- min(
  max(data_sample$ps_manual[data_sample$dschool == 1]),
  max(data_sample$ps_manual[data_sample$dschool == 0])
)

data_sample$CS_dummy <- 
  ifelse(data_sample$ps_manual >= CS_min & data_sample$ps_manual <= CS_max,  1, 0)

table(data_sample$CS_dummy)

# ---- Propensity Score Estimation and Common Support
print(prop.table(table(data_sample$CS_dummy)))

# ---- Propensity Score Estimation and Common Support
data_sample <- data_sample %>% filter(CS_dummy == 1)

# ---- A Parametric Approach
# Generate interactions of covariates with propensity score
for (v in X) {
  data_sample[[paste0("PX_", v)]] <- data_sample$ps_manual * data_sample[[v]]
}
PX_vars <- paste0("PX_", X)

# Quartic polynomial in ps_manual plus covariate interactions
fml_mte <- as.formula(paste(
  "learnhr00 ~",
  paste(X, collapse = " + "), "+",
  paste(PX_vars, collapse = " + "), "+",
  "ps_manual + I(ps_manual^2) + I(ps_manual^3) + I(ps_manual^4)"
))

Y_ps <- lm(fml_mte, data = data_sample)
summary(Y_ps)

# ---- A Parametric Approach
library(marginaleffects)

plot_slopes(Y_ps, variables = "ps_manual",
            condition = list(ps_manual = seq(0, 1, by = 0.01))) +
  labs(x = "Propensity score, P(Z, X)", y = "MTE") +
  theme_minimal()

# ---- Policy Relevant Treatment Effects
# Build MTE grid from parametric estimates
b <- coef(Y_ps)
ps_grid_vals <- seq(0, 1, by = 0.01)
mte_grid_vals <- (b["ps_manual"]
                  + 2 * b["I(ps_manual^2)"] * ps_grid_vals
                  + 3 * b["I(ps_manual^3)"] * ps_grid_vals^2
                  + 4 * b["I(ps_manual^4)"] * ps_grid_vals^3)

mte_grid_df <- data.frame(
  at_idx  = seq_along(ps_grid_vals),
  ps_grid = ps_grid_vals,
  margin  = mte_grid_vals
)

data_mte <- data_sample %>%
  mutate(at_idx = round(ps_manual * 100) + 1) %>%
  left_join(mte_grid_df, by = "at_idx")

# ---- Policy Relevant Treatment Effects
# Low resistance untreated
data_mte %>% filter(ps_manual >= 0.05, ps_manual < 0.20, dschool == 0) %>%
  summarise(mean_mte = mean(margin), n = n())

# ---- Policy Relevant Treatment Effects
# High resistance untreated
data_mte %>% filter(ps_manual >= 0.55, ps_manual < 0.70, dschool == 0) %>%
  summarise(mean_mte = mean(margin), n = n())

# ---- Policy Relevant Treatment Effects
# Re-estimate logit (same spec as above)
logit_ps2 <- glm(form_ps, data = data_mte, family = binomial(link = "logit"))

# Predict original linear index
data_mte$xb_orig_idx <- predict(logit_ps2, type = "link")

# Counterfactual: move everyone 0.1km closer, floor at zero
data_mte$kmsmp_policy <- pmax(data_mte$kmsmp - 0.1, 0)

# Swap out kmsmp contribution only (INT_* left unchanged)
kmsmp_coef <- coef(logit_ps2)["kmsmp"]
data_mte$xb_policy_idx <- (data_mte$xb_orig_idx
                            - kmsmp_coef * data_mte$kmsmp
                            + kmsmp_coef * data_mte$kmsmp_policy)

# Counterfactual propensity score
data_mte$ps_policy <- plogis(data_mte$xb_policy_idx)

# Identify shifted individuals
data_mte$shifted <- as.integer(
  data_mte$dschool == 0 & data_mte$ps_policy > data_mte$ps_manual
)
table(data_mte$shifted)

# ---- Policy Relevant Treatment Effects
# PRTE: average MTE over shifted individuals
data_mte %>% filter(shifted == 1) %>%
  summarise(PRTE = mean(margin), n = n())
