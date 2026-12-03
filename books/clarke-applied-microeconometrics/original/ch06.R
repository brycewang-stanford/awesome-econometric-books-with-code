# ---- Code Call-out 6.1: Non-parametric estimation procedures
df <- data.frame(x = seq(from = -3, to = 3, length.out = 500))
df$y <- sin(df$x) + rnorm(n = 500, sd = 0.1)
library(ggplot2)
ggplot() + 
  geom_point(data = df, aes(x = x, y = y), size = 1) +
  scale_x_continuous(limits = c(-3, 3),
                     breaks = seq(-3, 3, 1),
                     labels = seq(-3, 3, 1)) +
  scale_y_continuous(limits = c(-1.5, 1.5),
                     breaks = seq(-1.5, 1.5, 0.5),
                     labels = seq(-1.5, 1.5, 0.5)) +
  labs(title = "Simulated data",
       subtitle = latex2exp::TeX(paste0("y = \\sin{(x)} + ",
                                        "\\epsilon , ",
                                        "\\epsilon \\sim \\mathcal{N}(0,0.1)")))

# ---- Bandwidth and Kernel Choices
ggplot(data = df, aes(x = y)) +
  # Uniform kernel density
  geom_density(kernel = "rectangular", linewidth = 1, 
               aes(color = "Uniform")) +
  # Triangle kernel density
  geom_density(kernel = "triangular", linewidth = 1, 
               aes(color = "Triangle")) +
  # Normal kernel density
  geom_density(kernel = "gaussian", linewidth = 1, 
               aes(color = "Normal")) +
  # Epanechnikov
  geom_density(kernel = "epanechnikov", linewidth = 1, 
               aes(color = "Epanechnikov")) +
  scale_color_manual("Kernel Function",
                     values = c("Uniform" = "red",
                                "Triangle" = "purple",
                                "Normal" = "navy",
                                "Epanechnikov" = "cyan")) +
  labs(title = "Kernel density estimations",
       subtitle = "with different kernel functions",
       x = "y", y = "Density") +
  theme(legend.key = element_rect(fill = NA),
       legend.position = "bottom")

# ---- Bandwidth and Kernel Choices
ggplot(data = df, aes(x = y)) +
  # Optimal
  geom_density(kernel = "triangular", linewidth = 1, 
               aes(color = "Optimal")) +
  # 0.1
  geom_density(kernel = "triangular", bw = 0.1, linewidth = 1, 
               aes(color = "0.1")) +
  # 0.2
  geom_density(kernel = "triangular", bw = 0.2, linewidth = 1, 
               aes(color = "0.2")) +
  # 0.4
  geom_density(kernel = "triangular", bw = 0.4, linewidth = 1, 
               aes(color = "0.4")) +
  # 0.8
  geom_density(kernel = "triangular", bw = 0.8, linewidth = 1, 
               aes(color = "0.8")) +
  scale_color_manual("Bandwidth",
                     values = c("Optimal" = "purple",
                                "0.1" = "red",
                                "0.2" = "navy",
                                "0.4" = "forestgreen",
                                "0.8" = "magenta")) +
  labs(title = "Kernel density estimations",
       subtitle = "with different bandwidth for triangular kernel",
       x = "y", y = "Density") +
  theme(legend.key = element_rect(fill = NA),
        legend.position = "bottom")

# ---- Local Linear and Nadaraya-Watson Estimation
library(gplm)
NW_t <- kreg(x = df$x, y = df$y, kernel = "triangle")
NW_e <- kreg(x = df$x, y = df$y, kernel = "epanechnikov")

# ---- Local Linear and Nadaraya-Watson Estimation
library(locpol)
LLR_e <- locpol(data = df, formula = y ~ x, xeval = df$x)
LLR_t <- locpol(data = df, formula = y ~ x, xeval = df$x, kernel=TrianK)

# ---- Local Linear and Nadaraya-Watson Estimation
library(ggplot2)
ggplot() + 
  # Real data
  geom_point(data = df, aes(x = x, y = y), size = 1) +
  # Traingular NW
  geom_line(data = data.frame(x = NW_t[["x"]], y = NW_t[["y"]]), 
            aes(x = Var1, y = y, color = "NW Triangle"), linewidth = 1) +
  # Epanechnikov NW
  geom_line(data = data.frame(x = NW_e[["x"]], y = NW_e[["y"]]), 
            aes(x = Var1, y = y, color = "NW Epanechnikov"), linewidth = 1) +
  # Triangular LLR
  geom_line(data = data.frame(x = LLR_t$lpFit$x, y = LLR_t$lpFit$y), 
            aes(x = x, y = y, color = "LLR Triangle"), linewidth = 1) +
  # Epanechnikov LLR
  geom_line(data = data.frame(x = LLR_e$lpFit$x, y = LLR_e$lpFit$y), 
            aes(x = x, y = y, color = "LLR Epanechnikov"), linewidth = 1) +
  scale_color_manual("Method",
                     values = c("NW Triangle" = "red",
                                "NW Epanechnikov" = "cyan",
                                "LLR Triangle" = "purple",
                                "LLR Epanechnikov" = "forestgreen")) +
  labs(title = "Non-parametric regressions",
       subtitle = "with different methods",
       x = "x", 
       y = latex2exp::TeX(paste0("y = \\sin{(x)} + ",
                                        "\\epsilon , ",
                                        "\\epsilon \\sim ",
                                        "\\mathcal{N}(0,0.1)"))) +
  theme(legend.key = element_rect(fill = NA),
        legend.position = "bottom")

# ---- Local Linear and Nadaraya-Watson Estimation
# Estimate
NW_t1 <- kreg(x = df$x, y = df$y, kernel = "triangle", bandwidth = 0.25)
NW_t2 <- kreg(x = df$x, y = df$y, kernel = "triangle", bandwidth = 0.5)
LL_t1 <- locpol(data = df, formula = y ~ x, xeval = df$x, kernel=TrianK, bw=0.25)
LL_t2 <- locpol(data = df, formula = y ~ x, xeval = df$x, kernel=TrianK, bw=0.5)
# Plot
ggplot() + 
  # Real data
  geom_point(data = df, aes(x = x, y = y), size = 1) +
  # Bandwidth = 0.25 NW
  geom_line(data = data.frame(x = NW_t1[["x"]], y = NW_t1[["y"]]), 
            aes(x = Var1, y = y, color = "0.25 (NW)"), linewidth = 1) +
  # Bandwidth = 0.5 NW
  geom_line(data = data.frame(x = NW_t2[["x"]], y = NW_t2[["y"]]), 
            aes(x = Var1, y = y, color = "0.5 (NW)"), linewidth = 1) +
  # Bandwidth = 0.25 LL
  geom_line(data = data.frame(x = LL_t1$lpFit$x, y = LL_t1$lpFit$y), 
            aes(x = x, y = y, color = "0.25 (LL)"), linewidth = 1) +
  # Bandwidth = 0.5 LL
  geom_line(data = data.frame(x = LL_t2$lpFit$x, y = LL_t2$lpFit$y), 
            aes(x = x, y = y, color = "0.5 (LL)"), linewidth = 1) +
  scale_color_manual("Bandwidth",
                     values = c("0.25 (NW)" = "red",
                                "0.5 (NW)" = "cyan",
                                "0.25 (LL)" = "forestgreen",
                                "0.5 (LL)" = "blue")) +
  labs(title = "Non-parametric fits (NW and LLR)",
       subtitle = "with different bandwidth and triangle kernel",
       x = "x", 
       y = latex2exp::TeX(paste0("y = \\sin{(x)} + ",
                                        "\\epsilon , ",
                                        "\\epsilon \\sim ",
                                        "N(0,0.1)"))) +
  theme(legend.key = element_rect(fill = NA),
        legend.position = "bottom")

# ---- Examining the implications for regression-discontinuity estimation
df$y <- df$y + (df$x > 0)
ggplot() + 
  geom_point(data = df, aes(x = x, y = y), size = 1) +
  geom_vline(xintercept = 0, color = "red", linetype = "dashed", linewidth = 1) +
  scale_x_continuous(limits = c(-3, 3),
                     breaks = seq(-3, 3, 1),
                     labels = seq(-3, 3, 1)) +
  scale_y_continuous(limits = c(-1.5, 2.5),
                     breaks = seq(-1.5, 2.5, 0.5),
                     labels = seq(-1.5, 2.5, 0.5)) +
  labs(title = "Simulated data")

# ---- Examining the implications for regression-discontinuity estimation
rm(list = setdiff(ls(), "df"))
NW_l <- kreg(x = df$x[df$x <= 0], y = df$y[df$x <= 0], kernel = "triangle")
NW_r <- kreg(x = df$x[df$x > 0], y = df$y[df$x > 0], kernel = "triangle")
LLR_l <- locpol(data = df[df$x <= 0,], formula = y ~ x, xeval = df$x[df$x <= 0], kernel=TrianK)
LLR_r <- locpol(data = df[df$x > 0,], formula = y ~ x, xeval = df$x[df$x > 0], kernel=TrianK)
ggplot() + 
  # Data
  geom_point(data = df, aes(x = x, y = y), size = 1) +
  # Cut-off
  geom_vline(xintercept = 0, color = "red", linetype = "dashed", linewidth = 1) +
  # NW
  ## Left side
  geom_line(data = data.frame(x = NW_l[["x"]], y = NW_l[["y"]]), 
            aes(x = Var1, y = y, color = "NW"), linewidth = 1) +
  ## Right side
  geom_line(data = data.frame(x = NW_r[["x"]], y = NW_r[["y"]]), 
            aes(x = Var1, y = y, color = "NW"), linewidth = 1) +
  # LLR
  ## Left side
  geom_line(data = data.frame(x = LLR_l$lpFit$x, y = LLR_l$lpFit$y), 
            aes(x = x, y = y, color = "LLR"), linewidth = 1) +
  ## Right side
  geom_line(data = data.frame(x = LLR_r$lpFit$x, y = LLR_r$lpFit$y), 
            aes(x = x, y = y, color = "LLR"), linewidth = 1) +
  scale_color_manual("Method",
                     values = c("NW" = "blue",
                                "LLR" = "forestgreen")) +
  scale_x_continuous(limits = c(-3, 3),
                     breaks = seq(-3, 3, 1),
                     labels = seq(-3, 3, 1)) +
  scale_y_continuous(limits = c(-1.5, 2.5),
                     breaks = seq(-1.5, 2.5, 0.5),
                     labels = seq(-1.5, 2.5, 0.5)) +
  theme(legend.position = "bottom")

# ---- Examining the implications for regression-discontinuity estimation
library("dplyr")
# Matrix to store points
NWs_l  <- matrix(NA, ncol = nrow(NW_l$x), nrow = 1000)
NWs_r  <- matrix(NA, ncol = nrow(NW_r$x), nrow = 1000)
LLRs_l <- matrix(NA, ncol = nrow(LLR_l$lpFit), nrow = 1000)
LLRs_r <- matrix(NA, ncol = nrow(LLR_r$lpFit), nrow = 1000)

# ---- Examining the implications for regression-discontinuity estimation
# Monte Carlo experiment
for (i in 1:1000) {
  # Simulate data
  df_aux <- df 
  df_aux$y <- sin(df_aux$x) + (df_aux$x > 0) + rnorm(n = nrow(df), sd = 0.1)
  # Estimate
  ## NW
  NW_l_aux <- kreg(x = df_aux$x[df_aux$x <= 0],
                   y = df_aux$y[df_aux$x <= 0], kernel = "epanechnikov", bandwidth=0.25)
  NW_r_aux <- kreg(x = df_aux$x[df_aux$x > 0], 
                   y = df_aux$y[df_aux$x > 0], kernel = "epanechnikov", bandwidth=0.25)
  ## LLR
  LLR_l_aux <- locpol(data = df_aux[df_aux$x <= 0,], 
                      formula = y ~ x, 
                      xeval = df_aux$x[df_aux$x <= 0], bw=0.25)
  LLR_r_aux <- locpol(data = df_aux[df_aux$x > 0,], 
                      formula = y ~ x, xeval = df$x[df$x > 0], bw=0.25)
  # Store
  ## NW
  NWs_l[i,] <- NW_l_aux$y
  NWs_r[i,] <- NW_r_aux$y
  ## LLR
  LLRs_l[i,] <- LLR_l_aux$lpFit$y
  LLRs_r[i,] <- LLR_r_aux$lpFit$y
}

# ---- Examining the implications for regression-discontinuity estimation
# Retrieve quantiles 2.5 and 97.5
NWs_l_aux <- NW_l$x |> as.data.frame() |> mutate(p2_5 = NA, p97_5 = NA)
for (i in 1:nrow(NWs_l_aux)) {
  NWs_l_aux$p2_5[i] <- quantile(NWs_l[,i], 0.025)
  NWs_l_aux$p97_5[i] <- quantile(NWs_l[,i], 0.975)
}
NWs_r_aux <- NW_r$x |> as.data.frame() |> mutate(p2_5 = NA, p97_5 = NA)
for (i in 1:nrow(NWs_r_aux)) {
  NWs_r_aux$p2_5[i] <- quantile(NWs_r[,i], 0.025)
  NWs_r_aux$p97_5[i] <- quantile(NWs_r[,i], 0.975)
}
LLRs_l_aux <- LLR_l$lpFit$x |> as.data.frame() |> 
  mutate(p2_5 = NA, p97_5 = NA)
for (i in 1:nrow(LLRs_l_aux)) {
  LLRs_l_aux$p2_5[i] <- quantile(LLRs_l[,i], 0.025)
  LLRs_l_aux$p97_5[i] <- quantile(LLRs_l[,i], 0.975)
}
LLRs_r_aux <- LLR_r$lpFit$x |> as.data.frame() |> 
  mutate(p2_5 = NA, p97_5 = NA)
for (i in 1:nrow(LLRs_r_aux)) {
  LLRs_r_aux$p2_5[i] <- quantile(LLRs_r[,i], 0.025)
  LLRs_r_aux$p97_5[i] <- quantile(LLRs_r[,i], 0.975)
}

# ---- Examining the implications for regression-discontinuity estimation
# Plot
## NW
p1 <- ggplot() + 
  # Data
  geom_line(data = df, aes(x = x, y = sin(x) + (x > 0), color = "DGP"), 
            linewidth = 1, alpha = 0.7) +
  # Cut-off
  geom_vline(xintercept = 0, color = "red", linetype = "dashed", linewidth = 1) +
  # NW
  ## Left side
  geom_line(data = NWs_l_aux, aes(x = Var1, y = p2_5, color = "IC"), 
            linetype = "dashed", linewidth = 1) +
  geom_line(data = NWs_l_aux, aes(x = Var1, y = p97_5, color = "IC"), 
            linetype = "dashed", linewidth = 1) +
  ## Right side
  geom_line(data = NWs_r_aux, aes(x = Var1, y = p2_5, color = "IC"), 
            linetype = "dashed", linewidth = 1) +
  geom_line(data = NWs_r_aux, aes(x = Var1, y = p97_5, color = "IC"), 
            linetype = "dashed", linewidth = 1) +
  # Plot general settings
  scale_color_manual("", values = c("DGP" = "black",
                                    "IC" = "blue")) +
  scale_x_continuous(limits = c(-3, 3),
                     breaks = seq(-3, 3, 1),
                     labels = seq(-3, 3, 1)) +
  scale_y_continuous(limits = c(-1.5, 2.5),
                     breaks = seq(-1.5, 2.5, 0.5),
                     labels = seq(-1.5, 2.5, 0.5)) +
  labs(title = "Nadaraya-Watson Regression", x = "x", y = "y") +
  theme(legend.position = "bottom")

## Main LLR
p2 <- ggplot() + 
  # Data
  geom_line(data = df, aes(x = x, y = sin(x) + (x > 0), color = "DGP"), 
            linewidth = 1, alpha = 0.7) +
  # Cut-off
  geom_vline(xintercept = 0, color = "red", linetype = "dashed", linewidth = 1) +
  # LLR
  ## Left side
  geom_line(data = LLRs_l_aux, aes(x = `LLR_l$lpFit$x`, y = p2_5, color = "IC"),
            linetype = "dashed", linewidth = 1) +
  geom_line(data = LLRs_l_aux, aes(x = `LLR_l$lpFit$x`, y = p97_5, color = "IC"),
            linetype = "dashed", linewidth = 1) +
  ## Right side
  geom_line(data = LLRs_r_aux, aes(x = `LLR_r$lpFit$x`, y = p2_5, color = "IC"),
            linetype = "dashed", linewidth = 1) +
  geom_line(data = LLRs_r_aux, aes(x = `LLR_r$lpFit$x`, y = p97_5, color = "IC"),
            linetype = "dashed", linewidth = 1) +
  # Plot general settings
  scale_color_manual("", values = c("DGP" = "black",
                                    "IC" = "blue")) +
  scale_x_continuous(limits = c(-3, 3),
                     breaks = seq(-3, 3, 1),
                     labels = seq(-3, 3, 1)) +
  scale_y_continuous(limits = c(-1.5, 2.5),
                     breaks = seq(-1.5, 2.5, 0.5),
                     labels = seq(-1.5, 2.5, 0.5)) +
  labs(title = "Local Linear Regression", x = "x", y = "y") + 
  theme(legend.position = "bottom")

# Combine plots
library(ggpubr)
ggarrange(p1, p2, nrow = 1, common.legend = T, legend = "bottom")

# ---- Examining the implications for regression-discontinuity estimation
# Plot
## NW
p1 <- ggplot() + 
  # Data
  geom_line(data = df[df$x <= 0,], 
            aes(x = x, y = sin(x) + (x > 0), color = "DGP"),
            linewidth = 1, alpha = 0.7) +
  geom_line(data = df[df$x > 0,], 
            aes(x = x, y = sin(x) + (x > 0), color = "DGP"),
            linewidth = 1, alpha = 0.7) +
  # Cut-off
  geom_vline(xintercept = 0, color = "red", linetype = "dashed", linewidth = 1) +
  # NW
  ## Left side
  geom_line(data = NWs_l_aux, aes(x = Var1, y = p2_5, color = "IC"), 
            linetype = "dashed", linewidth = 1) +
  geom_line(data = NWs_l_aux, aes(x = Var1, y = p97_5, color = "IC"), 
            linetype = "dashed", linewidth = 1) +
  geom_line(data = NWs_r_aux, aes(x = Var1, y = p2_5, color = "IC"), 
            linetype = "dashed", linewidth = 1) +
  geom_line(data = NWs_r_aux, aes(x = Var1, y = p97_5, color = "IC"), 
            linetype = "dashed", linewidth = 1) +
  # Plot general settings
  scale_color_manual("", values = c("DGP" = "black",
                                    "CI" = "blue")) +
  scale_x_continuous(limits = c(-0.5, 0.5),
                     breaks = seq(-0.5, 0.5, 0.25),
                     labels = seq(-0.5, 0.5, 0.25)) +
  scale_y_continuous(limits = c(-0.75, 1.75),
                     breaks = seq(-1, 2, 0.5),
                     labels = seq(-1, 2, 0.5)) +
  labs(title = "Nadaraya-Watson Regression", x = "x", y = "y") +
  theme(legend.position = "bottom")
## Main LLR
p2 <- ggplot() + 
  # Data
  geom_line(data = df[df$x <= 0,], 
            aes(x = x, y = sin(x) + (x > 0), color = "DGP"),
            linewidth = 1, alpha = 0.7) +
  geom_line(data = df[df$x > 0,], 
            aes(x = x, y = sin(x) + (x > 0), color = "DGP"),
            linewidth = 1, alpha = 0.7) +
  # Cut-off
  geom_vline(xintercept = 0, color = "red", linetype = "dashed", linewidth = 1) +
  # LLR
  ## Left side
  geom_line(data = LLRs_l_aux, aes(x = `LLR_l$lpFit$x`, y = p2_5, color = "IC"),
            linetype = "dashed", linewidth = 1) +
  geom_line(data = LLRs_l_aux, aes(x = `LLR_l$lpFit$x`, y = p97_5, color = "IC"),
            linetype = "dashed", linewidth = 1) +
  ## Right side
  geom_line(data = LLRs_r_aux, aes(x = `LLR_r$lpFit$x`, y = p2_5, color = "IC"),
            linetype = "dashed", linewidth = 1) +
  geom_line(data = LLRs_r_aux, aes(x = `LLR_r$lpFit$x`, y = p97_5, color = "IC"),
            linetype = "dashed", linewidth = 1) +
  # Plot general settings
  scale_color_manual("", values = c("DGP" = "black",
                                    "CI" = "blue")) +
  scale_x_continuous(limits = c(-0.5, 0.5),
                     breaks = seq(-0.5, 0.5, 0.25),
                     labels = seq(-0.5, 0.5, 0.25)) +
  scale_y_continuous(limits = c(-0.75, 1.75),
                     breaks = seq(-1, 2, 0.5),
                     labels = seq(-1, 2, 0.5)) +
  labs(title = "Local Linear Regression", x = "x", y = "y") + 
  theme(legend.position = "bottom")

# Combine plots
library(ggpubr)
ggarrange(p1, p2, nrow = 1, common.legend = T, legend = "bottom")

# ---- Code Call-out 6.2: Implementing regression discontinuity estimators
library(tidyverse)
library(rdrobust)
library(haven)
library(ggthemes)
library(ggplot2)

# ---- Code Call-out 6.2: Implementing regression discontinuity estimators
# load data
dwi <- read_dta("data/Hansen_2015.dta")

dwi %>% colnames()

# ---- Code Call-out 6.2: Implementing regression discontinuity estimators
dwi <- dwi %>% 
  # create binary for cutoff
  mutate(dui = if_else(bac1 >= 0.08, 1, 0))

# ---- Code Call-out 6.2: Implementing regression discontinuity estimators
fig1 <-
  dwi %>%
    ggplot(aes(x = bac1)) +
    geom_histogram(binwidth = 0.001, fill = "skyblue") +
    geom_vline(aes(xintercept = 0.08), size = 1, linetype = 2,
               color = "tomato", alpha = 0.7) +
    geom_vline(aes(xintercept = 0.15), size = 1, linetype = 2,
               color = "tomato", alpha = 0.7) +
    labs(x = "BAC",
         y = "Frequency",
         title = "BAC histogram",
         subtitle = "Figure 1, Hansen (2015)") +
    scale_y_continuous(expand = expansion(mult = c(0, .1))) +
    theme_clean() + 
    theme(axis.text = element_text(size = 12),
          axis.title = element_text(size = 15),
          title = element_text(size = 15),
          plot.background = element_rect(color = "white"))

fig1

# ---- Code Call-out 6.2: Implementing regression discontinuity estimators
p_dui <- 
  dwi %>% 
    ggplot(aes(x = bac1, y = dui)) + 
    geom_point(alpha = 0.2) + 
    geom_vline(aes(xintercept = 0.08), linetype = 2, color = "tomato") + 
    labs(x = "BAC1", y = "DUI") + 
    theme_clean() +
    theme(plot.background = element_rect(color = "white")) +
    coord_fixed(ratio = 0.25)

p_dui

# ---- Code Call-out 6.2: Implementing regression discontinuity estimators
data <- read_dta("data/Hansen_2015.dta")
data$bac1 <- data$bac1 - 0.08

rdd_result <- rdrobust(data$recidivism, data$bac1, kernel = "uniform")

coef_rdrobust_value <- rdd_result$coef[1] 
print(coef_rdrobust_value)

# ---- Code Call-out 6.2: Implementing regression discontinuity estimators
data <- read_dta("data/Hansen_2015.dta")

data$bac1 <- data$bac1 - 0.08

rdd_result <- rdrobust(data$recidivism, data$bac1, kernel = "uniform")
coef_rdrobust_value <- rdd_result$coef[1]  # Save the RD estimate coefficient for reference

# Create a dummy variable `dui` that equals 1 if `bac1` is greater than 0, indicating DUI status
data$dui <- as.integer(data$bac1 > 0)

# Create an interaction term `bacXabove`
data$bacXabove <- data$bac1 * data$dui

# Run a manual OLS regression of recidivism on DUI status, centered BAC, and the interaction term
# Using lm() to estimate within the RD bandwidth manually if needed
ols_model <- lm(recidivism ~ dui + bac1 + bacXabove, data = data)

# Extract coefficients
b0 <- coef(ols_model)[1]
b_dui <- coef(ols_model)["dui"]
b_bac1 <- coef(ols_model)["bac1"]
b_bacXabove <- coef(ols_model)["bacXabove"]

# Generate predicted values for below and above threshold groups
data$y_below <- ifelse(data$bac1 < 0, b0 + b_bac1 * data$bac1, NA)
data$y_above <- ifelse(data$bac1 > 0, (b0 + b_dui) + (b_bac1 + b_bacXabove) * data$bac1, NA)


# Create the plot for predicted recidivism vs. centered BAC
ggplot(data, aes(x = bac1)) +
  geom_line(aes(y = y_below), color = "black") +
  geom_line(aes(y = y_above), color = "black") +
  geom_vline(xintercept = 0, color = "red", linetype = "solid", linewidth = 1) +  # Updated line width aesthetic
  labs(y = "Predicted Recidivism", x = "Normalized Blood Alcohol Content") +
  theme_minimal()

# ---- Code Call-out 6.2: Implementing regression discontinuity estimators
data <- read_dta("data/Hansen_2015.dta")
data$bac1 <- data$bac1 - 0.08

rdd_result <- rdrobust(data$recidivism, data$bac1, kernel = "uniform")
coef_rdrobust_value <- rdd_result$coef[1]  # Save the RD estimate coefficient for reference

# Create a dummy variable `dui` that equals 1 if `bac1` is greater than 0, indicating DUI status
data$dui <- as.integer(data$bac1 > 0)

# Run a manual OLS regression of recidivism on DUI status, centered BAC, and the interaction term within the RD bandwidth
# Extract the left and right bandwidths from rdrobust output
left_bandwidth <- rdd_result$bws[1]
right_bandwidth <- rdd_result$bws[2]

filtered_data <- subset(data, bac1 > -left_bandwidth & bac1 < right_bandwidth)


manual_ols <- lm(recidivism ~ dui + bac1 + I(bac1 * dui), data = filtered_data)

coef_manual <- coef(manual_ols)["dui"]

cat("Coeficiente de rdrobust con controles:", coef_rdrobust_value, "\n")

# ---- Code Call-out 6.2: Implementing regression discontinuity estimators
cat("Coeficiente manual con controles:", coef_manual, "\n")

# ---- Code Call-out 6.2: Implementing regression discontinuity estimators
data <- read_dta("data/Hansen_2015.dta")

# Center the `bac1` variable around the DUI threshold by subtracting 0.08
data$bac1 <- data$bac1 - 0.08

# Re-run rdrobust using the default triangular kernel density
library(rdrobust)
rdd_result_triangle <- rdrobust(data$recidivism, data$bac1)

# Extract the lower and upper bandwidths
lower <- -rdd_result_triangle$bws[1]
upper <- rdd_result_triangle$bws[2]

# Store the RD Robust coefficient for reference
coef_rdrobust_triangle <- rdd_result_triangle$coef[1]

# Display the results for comparison
cat("Our estimation bandwidth is from", lower, "to", upper, "\n")

# ---- Code Call-out 6.2: Implementing regression discontinuity estimators
cat("Our RD Robust coefficient is", coef_rdrobust_triangle, "\n")

# ---- Code Call-out 6.2: Implementing regression discontinuity estimators
data <- read_dta("data/Hansen_2015.dta")
# Center the `bac1` variable around the DUI threshold by subtracting 0.08
data$bac1 <- data$bac1 - 0.08

rdd_result <- rdrobust(data$recidivism, data$bac1)

# Generate weights
left_bandwidth <- rdd_result$bws[1]  # Left bandwidth from rdrobust
data$K <- left_bandwidth - abs(data$bac1)
data$K[data$K < 0] <- NA  # Replace negative values with NA

ggplot(data, aes(x = bac1, y = K)) +
  geom_line(color = "red", size = 1) +
  xlim(-0.05, 0.05) +
  labs(x = "Blood Alcohol Content (recentred)", y = "Kernel Weight") +
  theme_minimal()

# ---- Code Call-out 6.2: Implementing regression discontinuity estimators
data <- read_dta("data/Hansen_2015.dta")
data$bac1 <- data$bac1 - 0.08

rdd_result <- rdrobust(data$recidivism, data$bac1)

# Generate kernel weights based on the left bandwidth
left_bandwidth <- rdd_result$bws[1]
data$K <- left_bandwidth - abs(data$bac1)
data$K[data$K < 0] <- NA  # Replace negative weights with NA

# Create a dummy variable `dui` that equals 1 if `bac1` is greater than 0
data$dui <- as.integer(data$bac1 > 0)
coef_rdrobust_triangle <- rdd_result$coef[1]

# Estimate the "manual" RD using weighted regression with kernel weights
manual_ols <- lm(recidivism ~ dui + bac1 + I(bac1 * dui), data = data, weights = data$K)
coef_manual_triangle <- coef(manual_ols)["dui"]

cat(sprintf("rdrobust triangular kernel: %08.7f\n", coef_rdrobust_triangle))

# ---- Code Call-out 6.2: Implementing regression discontinuity estimators
cat(sprintf("manual triangular kernel  : %08.7f\n", coef_manual_triangle))

# ---- Code Call-out 6.2: Implementing regression discontinuity estimators
data <- read_dta("data/Hansen_2015.dta")
data$bac1 <- data$bac1 - 0.08

data$dui <- as.integer(data$bac1 > 0)

# Generate linear fit for the right-hand side (interaction term)
data$bacXabove <- data$bac1 * data$dui

# Generate quadratic fit
data$bac_sq <- data$bac1^2

# Generate quadratic fit for the right-hand side (interaction term)
data$bac_sqXabove <- data$bac_sq * data$dui

# ---- Code Call-out 6.2: Implementing regression discontinuity estimators
data <- read_dta("data/Hansen_2015.dta")
data$bac1 <- data$bac1 - 0.08

data$dui <- as.integer(data$bac1 > 0)

# Generate interaction terms for linear and quadratic fits
data$bacXabove <- data$bac1 * data$dui
data$bac_sq <- data$bac1^2
data$bac_sqXabove <- data$bac_sq * data$dui

rdd_result_quad <- rdrobust(data$recidivism, data$bac1, p = 2, kernel = "uniform")

# Extract the bandwidths from rdrobust for manual replication
left_bandwidth <- rdd_result_quad$bws[1]
right_bandwidth <- rdd_result_quad$bws[2]

# Manually replicate the quadratic RD estimate using OLS within the bandwidth
filtered_data <- subset(data, bac1 > -left_bandwidth & bac1 < right_bandwidth)
manual_ols_quad <- lm(recidivism ~ dui + bac1 + bacXabove + bac_sq + bac_sqXabove, data = filtered_data)

# Display the summary of the manual OLS regression
summary(manual_ols_quad)

# ---- Code Call-out 6.3: Fuzzy RDD, First Stages, and Reduced Forms
# Clean the environment
rm(list = ls())

# Load required libraries
library(foreign)
library(ggplot2)
library(rdrobust)
library(dplyr)

# Load data
data <- read.dta("data/Angrist_Lavy_1999.dta")

# ---- Code Call-out 6.3: Fuzzy RDD, First Stages, and Reduced Forms
data |>
  group_by(c_size) |>
  summarise(avgverb = mean(avgverb, na.rm = TRUE),
            classize = mean(classize, na.rm = TRUE)) |>
  ggplot(aes(x = c_size, y = classize)) +
  geom_line() +
  geom_vline(xintercept = c(39, 79), linetype = "dashed") +
  labs(x = "Cohort size", y = "Class size") +
  theme_minimal()

# ---- Estimating the “First Stage”
# Implement rdrobust with default settings (cut-off = 40)
first_stage_results <- rdrobust(data$classize, data$c_size, c = 40)
summary(first_stage_results)

# ---- Estimating the “First Stage”
# Extract coefficient for the first stage
coef_first_stage <- first_stage_results$coef["Conventional", "Coeff"]

# Extract the optimal bandwidth
bandwidth_fs <- first_stage_results$bws["h", "left"]
cat("Optimal bandwidth:", bandwidth_fs, "\n")

# ---- Estimating the “First Stage”
# Visualise the discontinuity in class size at 40 students
out <- rdplot(data$classize, data$c_size, c = 40,
              title = "", x.label = "Enrollment", y.label = "Class size")

# ---- Estimating the Reduced Form
# Implement rdrobust with the first-stage bandwidth (cut-off = 40)
reduced_form_results <- rdrobust(data$avgverb, data$c_size, c = 40, h = bandwidth_fs)
summary(reduced_form_results)

# ---- Estimating the Reduced Form
# Extract coefficient from the reduced form model
coef_reduced_form <- reduced_form_results$coef["Conventional", "Coeff"]

# ---- Estimating the Reduced Form
out <- rdplot(data$avgverb, data$c_size, c = 40, p = 3,
              title = "", x.label = "Enrollment",
              y.label = "Test scores Verbal (reading scores)")

# ---- Putting things together
# Run Fuzzy RD
fuzzy_rd_results <- rdrobust(data$avgverb, data$c_size, c = 40,
                             fuzzy = data$classize, h = bandwidth_fs)
summary(fuzzy_rd_results)

# ---- Putting things together
# Now compare with ratio of previously generated point estimates
manual_RDF <- coef_reduced_form / coef_first_stage
cat(sprintf("Fuzzy RD (Manual) Estimate: %9.3f\n", manual_RDF))

# ---- Working with the Optimal Bandwidth
# Estimate Fuzzy RD for optimal bandwidth
fuzzy_rd_results <- rdrobust(data$avgverb, data$c_size, c = 40,
                             fuzzy = data$classize)
summary(fuzzy_rd_results)

# ---- Working with the Optimal Bandwidth
fuzzy_bandwidth <- fuzzy_rd_results$bws["h", "left"]

# Estimate reduced form with this bandwidth
reduced_form_results <- rdrobust(data$avgverb, data$c_size, c = 40,
                                 h = fuzzy_bandwidth)
RF <- reduced_form_results$coef["Conventional", "Coeff"]

# Estimate first stage with this bandwidth
first_stage_results <- rdrobust(data$classize, data$c_size, c = 40,
                                h = fuzzy_bandwidth)
FS <- first_stage_results$coef["Conventional", "Coeff"]

# Compare with automatic implementation
cat(sprintf("Fuzzy RD (Manual) Estimate is: %9.3f\n", RF / FS))

# ---- Code Call-out 6.4: Manipulation and balance tests in RDD
library(haven)
library(dplyr)
library(ggplot2)
library(rdrobust)
library(rddensity)

# Load the dataset
df <- read_dta("data/Holden_2016.dta")

# Keep only primary schools and generate normalised running variable
df <- df %>% filter(stype == "E") %>%
  mutate(norm = api_rank - 643)

# Generate normalised scores for reading and math
df <- df %>%
  mutate(
    z_mathscore  = (mathscore     - mean(mathscore,     na.rm = TRUE)) / sd(mathscore,     na.rm = TRUE),
    z_readscore  = (readingscore  - mean(readingscore,  na.rm = TRUE)) / sd(readingscore,  na.rm = TRUE)
  )

# Generate average score
df <- df %>%
  mutate(average_score = rowMeans(select(., z_mathscore, z_readscore), na.rm = TRUE))

# ---- Tests of Balance of the Running Variable
ggplot(df, aes(x = norm)) +
  geom_histogram(bins = 50, color = "black", fill = "lightblue") +
  labs(
    x     = "Normalized API Score (norm)",
    y     = "Frequency",
    title = "Histogram of Norm Variable Around Cutoff"
  ) +
  theme_minimal()

# ---- Tests of Balance of the Running Variable
# Filter data after 2004
df_filtered <- df %>% filter(year > 2004)

# Run rddensity test
results <- rddensity(df_filtered$norm, c = 0, bino=FALSE)
summary(results)

# ---- Tests of Balance of the Running Variable
# Plot the density
rdplotdensity(results, df_filtered$norm)

# ---- Tests of Balance of the Running Variable
# Run rddensity with binomial test, window of 2 points
results_bino <- rddensity(df_filtered$norm, c = 0, binoW = 2)
summary(results_bino)

# ---- Tests of Covariate Balance
# Run rdrobust with main outcome
rdrobust_results <- rdrobust(
  y        = df %>% filter(year > 2004) %>% pull(average_score),
  x        = df %>% filter(year > 2004) %>% pull(norm),
  scalepar = -1
)
summary(rdrobust_results)

# ---- Tests of Covariate Balance
covars <- c(
  "average_score", "total", "pct_hi", "pct_wh",
  "pct_other", "fte_t", "fte_a", "fte_p", "classsize"
)

# ---- Tests of Covariate Balance
# Create a data frame to store results
rd_balance <- data.frame(
  variable = covars,
  mean     = NA_real_,
  RDest    = NA_real_,
  LB       = NA_real_,
  UB       = NA_real_
)

# Pre-treatment data
df_pre <- df %>% filter(year < 2004)

# Loop through each covariate
for (i in seq_along(covars)) {
  covar <- covars[i]

  # Compute mean of covariate in pre-treatment period
  rd_balance$mean[i] <- mean(df_pre[[covar]], na.rm = TRUE)

  # Implement rdrobust
  res <- rdrobust(
    y        = df_pre[[covar]],
    x        = df_pre$norm,
    scalepar = -1
  )
  cat(sprintf("RD estimate for variable %s is: %f\n", covar, res$coef["Conventional", "Coeff"]))

  # Save key results: use robust bias-corrected CI
  rd_balance$RDest[i] <- res$coef["Conventional",    "Coeff"]
  rd_balance$LB[i]    <- res$ci["Robust", "CI Lower"]
  rd_balance$UB[i]    <- res$ci["Robust", "CI Upper"]
}

# ---- Tests of Covariate Balance
print(rd_balance)

# ---- A Donut Regression Discontinuity
# Run rdrobust omitting observations within 2 points of the cut-off
rdrobust_results <- rdrobust(
  y        = df %>% filter(year > 2004, abs(norm) > 2) %>% pull(average_score),
  x        = df %>% filter(year > 2004, abs(norm) > 2) %>% pull(norm),
  scalepar = -1
)
summary(rdrobust_results)

# ---- A Donut Regression Discontinuity
# Generate variables to hold results
results_donut <- data.frame(
  radius = 0:6,
  RDest  = NA_real_,
  RD_LB  = NA_real_,
  RD_UB  = NA_real_
)

for (i in seq_along(results_donut$radius)) {
  r <- results_donut$radius[i]

  # Run donut RD
  res <- rdrobust(
    y        = df %>% filter(year > 2004, abs(norm) > r) %>% pull(average_score),
    x        = df %>% filter(year > 2004, abs(norm) > r) %>% pull(norm),
    scalepar = -1
  )

  # Save output
  results_donut$RDest[i] <- res$coef["Conventional",    "Coeff"]
  results_donut$RD_LB[i] <- res$ci["Robust", "CI Lower"]
  results_donut$RD_UB[i] <- res$ci["Robust", "CI Upper"]
}

# Plot results
ggplot(results_donut, aes(x = radius, y = RDest)) +
  geom_point() +
  geom_errorbar(aes(ymin = RD_LB, ymax = RD_UB), width = 0.2) +
  geom_hline(yintercept = 0, color = "red", linetype = "dashed") +
  labs(
    x     = "Radius of donut hole",
    y     = "Estimated Test Score Effect"
  ) +
  scale_y_continuous(labels = scales::number_format(accuracy = 0.1)) +
  theme_minimal() +
  theme(legend.position = "inside", legend.position.inside = c(0.85, 0.85))
