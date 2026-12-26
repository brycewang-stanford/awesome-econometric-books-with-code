# Chapter 27. Causal Survival Analysis
# https://brycewang-stanford.github.io/statspai-book/chapters/27-survival.html
# Run from the book's folder.
setwd("data/ch27")

# --- Curves and the log-rank test ---
library(haven)
library(survival)

nh <- as.data.frame(read_dta("nhefs27.dta"))
km <- survfit(Surv(survtime, death) ~ qsmk, data = nh, conf.type = "log-log")
summary(km, times = c(60, 120))
survdiff(Surv(survtime, death) ~ qsmk, data = nh)

# --- Adjusted survival curves ---
pm <- nh[rep(seq_len(nrow(nh)), nh$survtime), c("seqn", "qsmk", "survtime", "death", "sw")]
pm$time <- ave(pm$seqn, pm$seqn, FUN = seq_along) - 1
pm$event <- as.integer(pm$time == pm$survtime - 1 & pm$death == 1)

# quasibinomial: the same estimates as binomial, without a warning about the weights
haz <- glm(event ~ qsmk * (time + I(time^2)), data = pm, weights = sw, family = quasibinomial)
round(coef(haz), 7)

curve <- function(arm) {
  grid <- data.frame(qsmk = arm, time = 0:119)
  cumprod(1 - predict(haz, grid, type = "response"))[c(60, 120)]
}
rbind("others" = curve(0), "quitters" = curve(1))

# --- Restricted mean survival time ---
library(survRM2)

rmst2(nh$survtime, nh$death, nh$qsmk, tau = 120)

# --- The Cox model ---
raw <- coxph(Surv(survtime, death) ~ qsmk, data = nh, ties = "efron")
adj <- coxph(Surv(survtime, death) ~ qsmk + sex + race + age + smokeintensity + smokeyrs + wt71,
             data = nh, ties = "efron")
ipw <- coxph(Surv(survtime, death) ~ qsmk, data = nh, weights = sw, robust = TRUE, ties = "breslow")
t(sapply(list(unadjusted = raw, covariates = adj, weighted = ipw),
         function(m) summary(m)$conf.int["qsmk", c(1, 3, 4)]))

# --- Competing events ---
cr <- as.data.frame(read_dta("cr27.dta"))
cause_specific <- coxph(Surv(month, cause == 1) ~ drug, data = cr, ties = "efron")
summary(cause_specific)$conf.int

library(cmprsk)
fine_gray <- crr(cr$month, cr$cause, cov1 = cbind(drug = cr$drug), failcode = 1, cencode = 0)
summary(fine_gray)$conf.int
