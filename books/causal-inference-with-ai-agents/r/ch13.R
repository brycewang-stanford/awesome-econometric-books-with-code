# Chapter 13. The Experimental Benchmark: How Far Off Is Observational Data?
# https://brycewang-stanford.github.io/statspai-book/chapters/13-experimental-benchmark.html
# Run from the book's folder.
setwd("data/ch13")

# --- The experimental estimate ---
library(haven)

nsw <- as.data.frame(read_dta("nsw13.dta"))
trained <- subset(nsw, grp == 1)
t.test(trained$re78, subset(nsw, grp == 0)$re78)

# --- The naive comparison ---
t.test(trained$re78, subset(nsw, grp == 2)$re78)

# --- The regressions ---
library(fixest)

f <- re78 ~ treat + age + educ + black + hisp + married + nodegree + re74 + re75
fits <- lapply(c(experiment = 0, PSID = 2, CPS = 3), function(g)
  feols(f, data = subset(nsw, grp %in% c(1, g)), vcov = "HC2"))
t(sapply(fits, function(m)
  c(estimate = coef(m)[["treat"]], se = se(m)[["treat"]], n = nobs(m))))
