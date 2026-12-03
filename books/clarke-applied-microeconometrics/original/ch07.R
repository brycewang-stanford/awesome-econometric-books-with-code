# ---- Code call-out 7.1: Power curves
s1 <- (1 + (350 - 1) * 0.109) / (32 * 350)
s0 <- (1 + (350 - 1) * 0.109) / (33 * 350)

# Combined standard error
SE <- sqrt(2.456^2 * (s0 + s1))

power <- pnorm(0.571 / SE - qnorm(0.975))
power

# ---- Code call-out 7.1: Power curves
threshold <- (qnorm(0.8) + qnorm(0.975)) * SE

threshold

# ---- Code call-out 7.1: Power curves
s1 <- (1 + (350 - 1) * 0.109) / (32 * 350)
s0 <- (1 + (350 - 1) * 0.109) / (33 * 350)
SE <- sqrt(2.456^2 * (s0 + s1))

effect <- seq(0, 1, length.out = 51)
power  <- pnorm(effect / SE - qnorm(0.975))
df     <- data.frame(effect, power)


library(ggplot2)
library(scales)

ggplot(df, aes(x = effect, y = power)) +
  geom_line() +
  scale_x_continuous(
    name = expression("True effect " (tau)),
    breaks = seq(0, 1, by = 0.2),
    labels = number_format(accuracy = 0.1)
  ) +
  scale_y_continuous(
    name = "Power",
    limits = c(0, 1),
    breaks = seq(0, 1, by = 0.2),
    labels = number_format(accuracy = 0.1)
  ) +
  theme_minimal()

# ---- Code call-out 7.1: Power curves
SDs <- c(2.456, 2.372, 0.499, 0.500, 0.881, 0.542, 
         0.570, 0.659, 0.524, 0.660, 0.581, 2.613)
ICC <- c(0.109, 0.103, 0.016, 0.015, 0.021, 0.035, 
         0.005, 0.049, 0.015, 0.019, 0.014, 0.033)

n1 <- (1 + (350 - 1) * ICC) / (32 * 350)
n0 <- (1 + (350 - 1) * ICC) / (33 * 350)

SEs <- sqrt(SDs^2 * (n0 + n1))
effect <- seq(0, 1, length.out = 51)


power_mat <- sapply(SEs, function(se) {
    pnorm(effect / se - qnorm(0.975))
})

df <- data.frame(effect = effect, power_mat)
names(df)[-1] <- paste0("power_y", seq_along(SEs))

# ---- Code call-out 7.1: Power curves
library(tidyr)
library(dplyr)

# ---- Code call-out 7.1: Power curves
df_long <- df %>%
    pivot_longer(
        cols      = starts_with("power_y"),
        names_to  = "outcome",
        values_to = "power"
    ) %>%
    filter(effect < 0.6) %>%
    mutate(
        outcome = factor(
            outcome,
            levels = paste0("power_y", 1:12),
            labels = c(
                "Turkish score", "Math score",
                "Bullying (class)", "Bullying (school)",
                "Sensitivity", "Locus of control",
                "Impulsivity", "Perspective",
                "Wellbeing", "Belonging",
                "Autonomy", "Friendship"
            )
        )
    )

ggplot(df_long, aes(x = effect, y = power, color = outcome)) +
    geom_line() +
    scale_x_continuous(
        name   = expression("True effect " (tau)),
        breaks = seq(0, 0.6, by = 0.1),
        labels = number_format(accuracy = 0.1)
    ) +
    scale_y_continuous(
        name   = "Power",
        labels = number_format(accuracy = 0.1)
    ) +
    theme_minimal() +
    theme(
        legend.title = element_blank()
    )

# ---- Code call-out 7.1: Power curves
# individual‐randomisation standard error
SEind <- sqrt(2.456^2 / 22750)
effect <- seq(0, 1, length.out = 51)

powerNoCluster <- pnorm(effect / SEind - qnorm(0.975))
df_ind <- data.frame(effect, powerNoCluster)


ggplot(df_ind, aes(x = effect, y = powerNoCluster)) +
    geom_line() +
    scale_x_continuous(
        name   = expression("True effect " (tau)),
        breaks = seq(0, 1, by = 0.2),
        labels = number_format(accuracy = 0.1)
    ) +
    scale_y_continuous(
        name   = "Power",
        limits = c(0, 1),
        breaks = seq(0, 1, by = 0.2),
        labels = number_format(accuracy = 0.1)
    ) +
    theme_minimal()

# ---- Code call-out 7.1: Power curves
z80  <- qnorm(0.8)
z975 <- qnorm(0.975)

4*(z80+z975)^2/(0.4^2/2.456^2)

# ---- Code call-out 7.1: Power curves
4*(z80+z975)^2/(0.3^2/2.456^2)

# ---- Code call-out 7.1: Power curves
4*(z80+z975)^2/(0.2^2/2.456^2)

# ---- Code call-out 7.1: Power curves
4*(z80+z975)^2/(0.1^2/2.456^2)

# ---- Code call-out 7.1: Power curves
effect <- seq(0, 1, length.out = 51)


SE_04 <- sqrt(2.456^2 / 1184)
SE_03 <- sqrt(2.456^2 / 2104)
SE_02 <- sqrt(2.456^2 / 4734)
SE_01 <- sqrt(2.456^2 / 18938)

z975 <- qnorm(0.975)

power_04 <- pnorm(effect / SE_04 - z975)
power_03 <- pnorm(effect / SE_03 - z975)
power_02 <- pnorm(effect / SE_02 - z975)
power_01 <- pnorm(effect / SE_01 - z975)


df <- data.frame(
    effect,
    `N = 592`  = power_04,
    `N = 1,052` = power_03,
    `N = 2,367` = power_02,
    `N = 9,469` = power_01
)


df_long <- df %>%
    pivot_longer(-effect, names_to = "Sample", values_to = "Power") %>%
    filter(effect < 0.6)


ggplot(df_long, aes(x = effect, y = Power, color = Sample)) +
    geom_line() +
    scale_x_continuous(
        name   = expression("True effect " (tau)),
        breaks = seq(0, 0.6, by = 0.1),
        labels = number_format(accuracy = 0.1)
    ) +
    scale_y_continuous(
        name   = "Power",
        labels = number_format(accuracy = 0.1)
    ) +
    theme_minimal() +
    theme(legend.title = element_blank())

# ---- Code call-out 7.2: Bonferronni, Holm and Romano-Wolf Procedures
library(haven)
library(dplyr)

df <- read_dta("data/Charness_Gneezy_2009.dta") %>%
    mutate(bmi2 = na_if(bmi2, 0)) %>%
    select(-bmi_diff) %>%
    filter(one != 1)

# ---- Code call-out 7.2: Bonferronni, Holm and Romano-Wolf Procedures
vars <- c("bodyfat","pulse","weight","bmi","waist","sbp","dbp")
for (v in vars) {
    df[[paste0(v, "_diff")]] <- df[[paste0(v, "1")]] - df[[paste0(v, "3")]]
}

# ---- Code call-out 7.2: Bonferronni, Holm and Romano-Wolf Procedures
pvalues <- matrix(
    NA_real_,
    nrow = length(vars),
    ncol = 4,
    dimnames = list(
        vars,
        c("uncorrected", "Bonferroni", "Holm", "Romano-Wolf")
    )
)
pvalues

# ---- Code call-out 7.2: Bonferronni, Holm and Romano-Wolf Procedures
library(sandwich)
library(lmtest)

# ---- Code call-out 7.2: Bonferronni, Holm and Romano-Wolf Procedures
for (v in vars) {
  # Fit model
  formula <- as.formula(paste0(v, "_diff ~ eight"))
  model <- lm(formula, data = df)
  
  # Compute robust (HC1) SEs and display
  robust <- coeftest(model, vcov = vcovHC(model, type = "HC1"))
  print(robust)
}

# ---- Code call-out 7.2: Bonferronni, Holm and Romano-Wolf Procedures
vars <- c("bodyfat", "pulse", "waist", "bmi", "weight", "sbp", "dbp")

# ---- Code call-out 7.2: Bonferronni, Holm and Romano-Wolf Procedures
for (i in seq_along(vars)) {
    var <- vars[i]
    # Fit model
    model <- lm(as.formula(paste0(var, "_diff ~ eight")), data = df)
    # Robust SEs
    robust <- coeftest(model, vcov = vcovHC(model, type = "HC1"))
    # Extract p‐value for 'eight'
    p_val <- robust["eight", "Pr(>|t|)"]
    # Store in pvalues matrix (column 1 = "uncorrected")
    pvalues[i, "uncorrected"] <- p_val
}

pvalues

# ---- Bonferroni’s correction
# Bonferroni adjustment: p * 7, capped at 1
pvalues[, "Bonferroni"] <- pmin(pvalues[, "uncorrected"] * 7, 1)
pvalues

# ---- Holm’s correction
prev <- 0
for (i in seq_len(nrow(pvalues))) {
    # 8 refer to number of tests + 1, so this goes from 7, 6, ..., 1
    m <- 8 - i
    pval <- min(pvalues[i, "uncorrected"] * m, 1)
  
    # enforce monotonicity
    if (pval < prev) {
        pvalues[i, "Holm"] <- prev
    } else {
        pvalues[i, "Holm"] <- pval
        prev <- pval
    }
}
pvalues

# ---- Romano-Wolf
# Number of bootstrap replications
B <- 5000

# Create a data frame with B rows and the specified columns, initialized to NA
bstraps <- data.frame(matrix(nrow = B, ncol = length(vars)))
colnames(bstraps) <- vars

# ---- Romano-Wolf
beta  <- setNames(numeric(length(vars)), vars)
tstat <- setNames(numeric(length(vars)), vars)

for (v in vars) {
    model <- lm(as.formula(paste0(v, "_diff ~ eight")), data = df)
    coef  <- coef(model)["eight"]
    se    <- sqrt(vcovHC(model, type = "HC1")["eight","eight"])
    beta[v]  <- coef
    tstat[v] <- coef / se
}

beta

# ---- Romano-Wolf
tstat

# ---- Romano-Wolf
# Bootstrap loop
for (b in seq_len(B)) {
    df_boot <- df[sample(nrow(df), replace = TRUE), ]
    for (v in vars) {
        model_boot <- lm(as.formula(paste0(v, "_diff ~ eight")), data = df_boot)
        se_boot    <- sqrt(vcovHC(model_boot, type = "HC1")[ "eight","eight" ])
        t_val      <- abs((coef(model_boot)["eight"] - beta[v]) / se_boot)
        bstraps[b, v] <- t_val
    }
}

# ---- Romano-Wolf
library(ggplot2)
ggplot(bstraps, aes(x = bodyfat)) +
    geom_histogram(binwidth = 0.1) +
    labs(
        x       = "Bootstrap null |t-statistic|",
        y       = "Density"
    ) +
    theme_minimal()

# ---- Romano-Wolf
library(tidyr)

bstraps <- bstraps %>%
  mutate(
    null_bodyfat = pmax(bodyfat, pulse, waist, bmi, weight, sbp, dbp),
    null_pulse   = pmax(pulse, waist, bmi, weight, sbp, dbp),
    null_waist   = pmax(waist, bmi, weight, sbp, dbp),
    null_bmi     = pmax(bmi, weight, sbp, dbp),
    null_weight  = pmax(weight, sbp, dbp),
    null_sbp     = pmax(sbp, dbp),
    null_dbp     = dbp
  )


bstraps_long <- bstraps %>%
  select(starts_with("null_")) %>%
  pivot_longer(
    cols      = everything(),
    names_to  = "variable",
    values_to = "value"
  ) %>%
  mutate(variable = factor(
    variable,
    levels = c("null_bodyfat","null_pulse","null_waist","null_bmi",
               "null_weight","null_sbp","null_dbp"),
    labels = c("Body fat","Pulse","Waist","BMI",
               "Weight","Sistolic BP","Diastolic BP")
  ))

# ---- Romano-Wolf
ggplot(bstraps_long, aes(x = value, color = variable)) +
  geom_density() +
  labs(
    x     = "Bootstrap |t-statistic| under the null",
    y     = "Density",
    color = NULL
  ) +
  theme_minimal() +
  theme(legend.position = c(0.85, 0.85))

# ---- Romano-Wolf
prev <- 0
for (i in seq_along(vars)) {
  null_vals <- do.call(pmax, c(bstraps[vars[i:length(vars)]], na.rm = TRUE))
  p <- mean(null_vals > abs(tstat[vars[i]]))
  if (p < prev) p <- prev
  pvalues[i, "Romano-Wolf"] <- p
  prev <- p
}
pvalues

# ---- Romano-Wolf
library(fixest)

# ---- Romano-Wolf
library(wildrwolf)

set.seed(121316)

fits <- lapply(vars, function(v) {
  feols(as.formula(paste0(v, "_diff ~ eight")), data = df, se = "hetero")
})

rw_tbl <- rwolf(models = fits, param = "eight", B = 5000)

# ---- Romano-Wolf
print(rw_tbl)

# ---- A Simple Illustration of Over-Rejection with Multiple Hypotheses
rm(list = ls())
set.seed(121316)

K <- 10
n <- 100
treat <- as.numeric(runif(n) > 0.5)

for (k in seq_len(K)) {
    y <- 2 + 0*treat + rnorm(n)
    model <- lm(y ~ treat)
  
    beta <- coef(model)["treat"]
    se   <- summary(model)$coefficients["treat", "Std. Error"]
    z    <- beta / se
    p_val <- pnorm(abs(z))
    cat(sprintf("p-value of test %d is: %g\n", k, p_val))
}

# ---- A Simple Illustration of Over-Rejection with Multiple Hypotheses
set.seed(1213)
S <- 5000
K <- 10

rejectK <- propK <- prop2K <- 0

for(s in 1:S) {
    # binary 0/1 treatment
    treat <- rbinom(100, 1, 0.5)
    rejectAny <- 0
    for(k in 1:K) {
        y <- 2 + 0*treat + rnorm(100)
        m <- lm(y ~ treat)
        z <- coef(m)["treat"] / summary(m)$coefficients["treat", "Std. Error"]
        if (abs(z) > qnorm(0.975)) {
            rejectK   <- rejectK + 1
            rejectAny <- rejectAny + 1
        }
    }
    if (rejectAny > 0) propK  <- propK + 1
    if (rejectAny > 1) prop2K <- prop2K + 1
}

mtr <- rejectK / (K * S)
ptr <- propK   / S
p2r <- prop2K  / S

cat("Total Tests Rejected: ", rejectK, "\n")

# ---- A Simple Illustration of Over-Rejection with Multiple Hypotheses
cat("Mean Tests Rejected:  ", sprintf("%04.3f", mtr), "\n")

# ---- A Simple Illustration of Over-Rejection with Multiple Hypotheses
cat("Proportion ≥1 rejections: ", sprintf("%04.3f", ptr), "\n")

# ---- A Simple Illustration of Over-Rejection with Multiple Hypotheses
cat("Proportion ≥2 rejections: ", sprintf("%04.3f", p2r), "\n")

# ---- A Simple Illustration of Over-Rejection with Multiple Hypotheses
set.seed(1213)
S <- 5000

results <- data.frame(
    numvars    = 1:20,
    propreject = NA_real_,
    prejectAny = NA_real_
)

for (K in seq_len(20)) {
    rejectK    <- 0
    propAnyK   <- 0
  
    for (s in seq_len(S)) {
          treat     <- rbinom(100, 1, 0.5)
          rejectAny <- 0
      
          for (k in seq_len(K)) {
                y     <- 2 + 0*treat + rnorm(100)
                m     <- lm(y ~ treat)
                z     <- coef(m)["treat"] / summary(m)$coefficients["treat", "Std. Error"]
                if (abs(z) > qnorm(0.975)) {
                    rejectK    <- rejectK + 1
                    rejectAny  <- rejectAny + 1
                }
          }
      
          if (rejectAny > 0) propAnyK <- propAnyK + 1
    }
  
    results$propreject[K] <- rejectK / (K * S)
    results$prejectAny[K] <- propAnyK / S
}

results

# ---- A Simple Illustration of Over-Rejection with Multiple Hypotheses
library(ggplot2)
library(tidyr)
library(dplyr)

df_long <- results %>%
    pivot_longer(
        cols = c(propreject, prejectAny),
        names_to = "Metric",
        values_to = "Proportion"
    ) %>%
    mutate(
        Metric = factor(
          Metric,
          levels = c("propreject", "prejectAny"),
          labels = c("Proportion of all hypotheses",
                     "Proportion at least 1 rejection"
          )
      )
  )

ggplot(df_long, aes(x = numvars, y = Proportion, color = Metric)) +
    geom_line() +
    scale_y_continuous(
        name = "Proportion rejected hypotheses",
        labels = scales::number_format(accuracy = 0.1)
    ) +
    scale_x_continuous(
        name = "Number of variables in class",
        breaks = seq(1, 20, by = 1)
    ) +
    labs(color = NULL) +
    theme_minimal()

# ---- Indexes and Dimension Reduction
set.seed(1213)
n <- 1000
r <- 0.9

corr <- matrix(r, nrow = 10, ncol = 10)
diag(corr) <- 1

library(MASS)

# ---- Indexes and Dimension Reduction
u <- mvrnorm(n, mu = rep(0, 10), Sigma = corr)
df <- as.data.frame(u)
names(df) <- paste0("u", 1:10)

df$treat <- as.numeric(runif(n) > 0.5)

for (i in 1:9) {
    df[[paste0("y", i)]] <- df[[paste0("u", i)]]
}

df$y10 <- 0.5 * df$treat + df$u10
df$y11 <- 0.5 * df$treat + rnorm(n)

# ---- Indexes and Dimension Reduction
anderson_index <- function(df, y_vars, control_indicator) {
    # Subset to control group
    df_control <- df[control_indicator, y_vars]
    
    # Standardise using control group mean and SD
    means <- colMeans(df_control, na.rm = TRUE)
    sds   <- apply(df_control, 2, sd, na.rm = TRUE)
    
    y_std <- sweep(sweep(df[y_vars], 2, means, "-"), 2, sds, "/")
    
    # Covariance matrix from standardised control group outcomes
    y_std_control <- y_std[control_indicator, ]
    cov_matrix    <- cov(y_std_control)
    
    # Invert the covariance matrix
    cov_inv <- solve(cov_matrix)
    
    # Weights are row sums of the inverse covariance matrix
    weights <- rowSums(cov_inv)
    
    # Weighted average across outcomes for each observation
    index <- as.matrix(y_std) %*% weights / sum(weights)
    
    return(as.numeric(index))
}

# ---- Indexes and Dimension Reduction
library(sandwich)
library(lmtest)

y_vars <- paste0("y", 1:10)

# Anderson's index
control_idx <- df$treat == 0
df$AndersonIndex <- anderson_index(df, y_vars, control_idx)

# Principal‐component index
pca_model <- prcomp(df[y_vars], center = TRUE, scale. = FALSE)
df$PCIndex <- pca_model$x[, 1]

# Summary index
df$SumIndex <- rowSums(df[y_vars])

# Regressions with robust SEs
for (idx in c("AndersonIndex", "SumIndex", "PCIndex")) {
    m <- lm(as.formula(paste(idx, "~ treat")), data = df)
    print(coeftest(m, vcov = vcovHC(m, type = "HC1")))
}

# ---- Indexes and Dimension Reduction
vars2 <- c(paste0("y", 1:9), "y11")
control_idx <- df$treat == 0

pca2 <- prcomp(df[vars2], center = TRUE, scale. = FALSE)
df$PCIndex2       <- pca2$x[, 1]
df$SumIndex2      <- rowSums(df[vars2])
df$AndersonIndex2 <- anderson_index(df, vars2, control_idx)

summary(lm(AndersonIndex2 ~ treat, data = df))

# ---- Indexes and Dimension Reduction
summary(lm(SumIndex2      ~ treat, data = df))

# ---- Indexes and Dimension Reduction
summary(lm(PCIndex2       ~ treat, data = df))

# ---- Indexes and Dimension Reduction
set.seed(1213)
S <- 500
n <- 1000
r <- 0.9
library(MASS)
corr <- matrix(r, 10, 10)
diag(corr) <- 1
results <- data.frame(matrix(NA_real_, nrow=S, ncol=12))
colnames(results) <- c(
  "AndersonA_t","AndersonB_t","AndersonC_t","AndersonD_t",
  "PCA_t","PCB_t","PCC_t","PCD_t",
  "SumA_t","SumB_t","SumC_t","SumD_t"
)
for(s in 1:S){
    u <- mvrnorm(n, rep(0,10), corr)
    df <- as.data.frame(u)
    names(df) <- paste0("u",1:10)
    df$treat <- rbinom(n,1,0.5)
    for(i in 1:10){
        df[[paste0("y",i)]]  <- 1 + 0*  df$treat + df[[paste0("u",i)]]
        df[[paste0("yr",i)]] <- 1 + 0.5*df$treat + df[[paste0("u",i)]]
    }
    df$yr11 <- 1 + 0.5*df$treat + rnorm(n)
    idxC <- df$treat==0

    #define variable groups
    ys   <- paste0("y",1:10)
    Bvars <- c(paste0("y",1:9),"yr10")
    Cvars <- c(paste0("y",1:9),"yr11")
    Dvars <- paste0("yr",1:10)

    #define Anderson Index
    df$AndersonIndexA <- anderson_index(df, ys, idxC)
    df$AndersonIndexB <- anderson_index(df, Bvars, idxC)
    df$AndersonIndexC <- anderson_index(df, Cvars, idxC)
    df$AndersonIndexD <- anderson_index(df, Dvars, idxC)

    #define Principal Components
    df$PCIndexA  <- prcomp(df[ys], center=TRUE)$x[,1]
    df$PCIndexB  <- prcomp(df[Bvars], center=TRUE)$x[,1]
    df$PCIndexC  <- prcomp(df[Cvars], center=TRUE)$x[,1]
    df$PCIndexD  <- prcomp(df[Dvars], center=TRUE)$x[,1]

    #define Summary index
    df$SumIndexA <- rowSums(df[ys])
    df$SumIndexB <- rowSums(df[Bvars])
    df$SumIndexC <- rowSums(df[Cvars])
    df$SumIndexD <- rowSums(df[Dvars])

    tvals <- numeric(12)
    m <- lm(AndersonIndexA ~ treat, df);  tvals[1] <- summary(m)$coefficients["treat","t value"]
    m <- lm(AndersonIndexB ~ treat, df);  tvals[2] <- summary(m)$coefficients["treat","t value"]
    m <- lm(AndersonIndexC ~ treat, df);  tvals[3] <- summary(m)$coefficients["treat","t value"]
    m <- lm(AndersonIndexD ~ treat, df);  tvals[4] <- summary(m)$coefficients["treat","t value"]
    m <- lm(PCIndexA       ~ treat, df);  tvals[5] <- summary(m)$coefficients["treat","t value"]
    m <- lm(PCIndexB       ~ treat, df);  tvals[6] <- summary(m)$coefficients["treat","t value"]
    m <- lm(PCIndexC       ~ treat, df);  tvals[7] <- summary(m)$coefficients["treat","t value"]
    m <- lm(PCIndexD       ~ treat, df);  tvals[8] <- summary(m)$coefficients["treat","t value"]
    m <- lm(SumIndexA      ~ treat, df);  tvals[9] <- summary(m)$coefficients["treat","t value"]
    m <- lm(SumIndexB      ~ treat, df); tvals[10] <- summary(m)$coefficients["treat","t value"]
    m <- lm(SumIndexC      ~ treat, df); tvals[11] <- summary(m)$coefficients["treat","t value"]
    m <- lm(SumIndexD      ~ treat, df); tvals[12] <- summary(m)$coefficients["treat","t value"]
    results[s,] <- tvals
}

# ---- Indexes and Dimension Reduction
xlims <- c(-3, 11)
xbreaks <- seq(-3, 11, by = 1)

# Variables to plot
vars_Anderson <- c("AndersonA_t","AndersonB_t","AndersonC_t","AndersonD_t")

for (var in vars_Anderson) {
    ggplot(results, aes_string(x = var)) +
        geom_histogram(aes(y = ..density..), bins = 30, fill = "grey", color = "black") +
        stat_function(fun = dnorm, args = list(mean = 0, sd = 1), color = "red") +
        scale_x_continuous(limits = xlims, breaks = xbreaks) +
        labs(
            x = expression(italic(t) ~ "statistic"),
            y = "Density"
        ) +
        theme_minimal() +
        theme(legend.position = "none")
}

# ---- Indexes and Dimension Reduction
# Variables to plot
vars_pc <- c("PCA_t", "PCB_t", "PCC_t", "PCD_t")

for (var in vars_pc) {
    ggplot(results, aes_string(x = var)) +
        geom_histogram(aes(y = ..density..), bins = 30, fill = "grey", color = "black") +
        stat_function(fun = dnorm, args = list(mean = 0, sd = 1), color = "red") +
        scale_x_continuous(limits = xlims, breaks = xbreaks) +
        labs(
            x = expression(italic(t) ~ "statistic"),
            y = "Density"
        ) +
        theme_minimal() +
        theme(legend.position = "none")
}

# ---- Indexes and Dimension Reduction
# Variables to plot
vars_sum <- c("SumA_t", "SumB_t", "SumC_t", "SumD_t")

for (var in vars_sum) {
    ggplot(results, aes_string(x = var)) +
        geom_histogram(aes(y = ..density..), bins = 30, fill = "grey", color = "black") +
        stat_function(fun = dnorm, args = list(mean = 0, sd = 1), color = "red") +
        scale_x_continuous(limits = c(-3, 11), breaks = seq(-3, 11, by = 1)) +
        labs(x = expression(italic(t) - " statistic"), y = "Density") +
        theme_minimal() +
        theme(legend.position = "none")
}
