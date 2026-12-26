# Chapter 7. Blocked and Cluster-Randomized Experiments, and Power
# https://brycewang-stanford.github.io/statspai-book/chapters/07-cluster-block-power.html
# Run from the book's folder.
setwd("data/ch07")

# --- Power ---
# R's power.t.test has no option for clusters, so write the formula once
J <- 40; m <- 25; rho <- 0.10
se <- function(J) sqrt(4 * (1 + (m - 1) * rho) / (J * m))  # outcome with SD 1
z <- qnorm(0.975)

power <- function(J, d) pnorm(d / se(J) - z) + pnorm(-d / se(J) - z)
power(40, 0.25)  # 20 + 20 villages of 25
(z + qnorm(0.80)) * se(40)  # minimum detectable effect
villages <- 10:200
min(villages[power(villages, 0.25) >= 0.80])  # villages needed

power.t.test(n = 500, delta = 0.25)$power  # 1,000 people, no clusters

# --- The intraclass correlation ---
library(haven)

trial <- read_dta("trial07.dta")
ms <- summary(aov(y ~ factor(cluster_id), data = trial))[[1]][["Mean Sq"]]
(ms[1] - ms[2]) / (ms[1] + (25 - 1) * ms[2])

# --- Analysing the trial ---
library(estimatr)
library(fixest)

feols(y ~ treatment, data = trial, vcov = "HC2")
feols(y ~ treatment, data = trial, cluster = ~cluster_id)

# the CR2 variance of the last row of the Python table
cr2 <- lm_robust(y ~ treatment, data = trial, clusters = cluster_id, se_type = "CR2")
unlist(tidy(cr2)[2, c("estimate", "std.error", "df", "p.value")])

# --- Few clusters ---
library(fwildclusterboot)
library(ri2)

small <- as.data.frame(read_dta("small07.dta"))
feols(y ~ treatment, data = small, cluster = ~cluster_id)

set.seed(2026)
# boottest() warns that ten villages allow only 1,024 sign patterns; it uses them all
boot <- suppressWarnings(suppressMessages(
  boottest(lm(y ~ treatment, data = small), clustid = "cluster_id", param = "treatment", B = 9999)))
c(p_wild_bootstrap = boot$p_val)

villages <- declare_ra(clusters = small$cluster_id, m = 6)
summary(conduct_ri(y ~ treatment, assignment = "treatment", declaration = villages,
                   sharp_hypothesis = 0, data = small))

# --- Matched pairs ---
paired <- read_dta("paired07.dta")
means <- aggregate(y ~ pair + treatment, data = paired, FUN = mean)
wide <- reshape(means, idvar = "pair", timevar = "treatment", direction = "wide")
t.test(wide$y.1, wide$y.0, paired = TRUE)
