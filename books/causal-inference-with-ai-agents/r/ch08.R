# Chapter 8. When Experiments Break: Noncompliance, Attrition and Interference
# https://brycewang-stanford.github.io/statspai-book/chapters/08-broken-experiments.html
# Run from the book's folder.
setwd("data/ch08")

# --- The complier average effect ---
library(haven)
library(fixest)

th <- read_dta("thornton_hiv.dta")
ru <- subset(th, site == 3 & !is.na(got) & !is.na(any))
iv <- feols(numcond ~ 1 | got ~ any, data = ru, vcov = "HC1")
summary(iv)
fitstat(iv, ~ ivwald1)

# --- Attrition ---
ru$followed <- as.integer(!is.na(ru$numcond))
tab <- table(any = ru$any, followed = ru$followed)
round(prop.table(tab, margin = 1), 4)
chisq.test(tab, correct = FALSE)

# trim the arm with the higher follow-up rate by its excess share
rate <- tapply(ru$followed, ru$any, mean)
p <- (rate["1"] - rate["0"]) / rate["1"]

y1 <- sort(ru$numcond[ru$any == 1 & ru$followed == 1])
y0 <- ru$numcond[ru$any == 0 & ru$followed == 1]
k <- round(p * length(y1))  # people to trim
c(trimmed = k, share = unname(p))
c(lower = mean(head(y1, -k)) - mean(y0), upper = mean(tail(y1, -k)) - mean(y0))
