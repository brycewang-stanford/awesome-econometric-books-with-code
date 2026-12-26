# Chapter 12. Confounding, Selection Bias and Measurement Bias
# https://brycewang-stanford.github.io/statspai-book/chapters/12-bias.html
# Run from the book's folder.
setwd("data/ch12")

# --- The selection model ---
library(haven)
library(sampleSelection)

women <- as.data.frame(read_dta("women12.dta"))
two_step <- selection(employed ~ course + educ + kids, lnwage ~ course + educ,
                      data = women, method = "2step")
ml <- selection(employed ~ course + educ + kids, lnwage ~ course + educ,
                data = women, method = "ml")
summary(two_step)
summary(ml)

# --- Measurement error ---
library(eivtools)
library(simex)

tr <- as.data.frame(read_dta("trainees12.dta"))
reliability <- cor(tr$reported, tr$reported2)
eiv <- eivreg(earn ~ reported, data = tr, reliability = c(reported = reliability))
c(reliability = reliability, slope = coef(eiv)[["reported"]],
  se = sqrt(vcov(eiv)["reported", "reported"]))

# simulation-extrapolation, error SD from the two reports
naive <- lm(earn ~ reported, data = tr, x = TRUE, y = TRUE)
sigma_u <- sd(tr$reported - tr$reported2) / sqrt(2)
set.seed(12)
for (shape in c("quadratic", "nonlinear")) {
  fit <- simex(naive, SIMEXvariable = "reported", measurement.error = sigma_u,
               B = 100, fitting.method = shape, jackknife.estimation = FALSE)
  row <- summary(fit)$coefficients$asymptotic["reported", ]
  cat(sprintf("simex, %-9s  slope %.4f  se %.4f\n", shape, row[1], row[2]))
}
