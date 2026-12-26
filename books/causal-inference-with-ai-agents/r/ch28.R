# Chapter 28. Mediation and Mechanisms
# https://brycewang-stanford.github.io/statspai-book/chapters/28-mediation.html
# Run from the book's folder.
setwd("data/ch28")

# --- sp.mediate, and three Stata commands ---
library(haven)
library(mediation)

clean <- as.data.frame(read_dta("med28.dta"))
med_fit <- lm(appetite ~ quit + age, data = clean)
out_fit <- lm(gain ~ quit + appetite + age, data = clean)
set.seed(28)
summary(mediate(med_fit, out_fit, treat = "quit", mediator = "appetite",
                robustSE = TRUE, sims = 1000))

# --- How wrong would the assumption have to be? sp.mediate_sensitivity ---
cohort <- as.data.frame(read_dta("med28u.dta"))
med_u <- mediate(lm(appetite ~ quit + age, data = cohort),
                 lm(gain ~ quit + appetite + age, data = cohort),
                 treat = "quit", mediator = "appetite", sims = 200)
sens <- medsens(med_u, rho.by = 0.01, effect.type = "indirect")
c("rho at which the indirect effect is 0" = sens$err.cr.d)
