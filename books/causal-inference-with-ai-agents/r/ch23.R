# Chapter 23. Difference-in-Differences
# https://brycewang-stanford.github.io/statspai-book/chapters/23-difference-in-differences.html
# Run from the book's folder.
setwd("data/ch23")

# --- The 2x2 ---
library(haven)
library(fixest)

med <- as.data.frame(read_dta("medicaid23.dta"))
two <- subset(med, year %in% c(2013, 2014))
did <- feols(rate ~ treated | state_id + year, data = two, weights = ~set_wt, cluster = ~state_id)
did

# Stata's didregress also counts the 39 state effects
se(did, ssc = ssc(K.fixef = "full"))["treated"]

# --- All eleven years ---
feols(rate ~ treated | county_code + year, data = med, weights = ~set_wt, cluster = ~state_id)

# --- Two tests, one file, two verdicts ---
pre <- subset(med, year <= 2013)

# linear trends: does the slope before treatment differ between the groups?
trend <- feols(rate ~ expand:year | county_code + year, data = pre,
               weights = ~set_wt, cluster = ~state_id)
unlist(wald(trend, "expand", print = FALSE)[c("stat", "p", "df1", "df2")])

# the four event-study coefficients before treatment, 2013 as the reference
event <- feols(rate ~ i(year, expand, ref = 2013) | county_code + year, data = med,
               weights = ~set_wt, cluster = ~state_id)
unlist(wald(event, "year::(2009|2010|2011|2012)", print = FALSE)[c("stat", "p", "df1", "df2")])

# --- In StatsPAI, Stata and R ---
ddd <- as.data.frame(read_dta("ddd23.dta"))
two <- subset(ddd, year %in% c(2013, 2014))
triple <- feols(rate ~ expand * post * poor, data = two, weights = ~set_wt, cluster = ~state_id)
keep <- c("expand:post", "post:poor", "expand:post:poor")
cbind(coeftable(triple)[keep, 1:2], confint(triple)[keep, ])

# --- In Stata and in R ---
dose <- as.data.frame(read_dta("dose23.dta"))
base <- mean(dose$change[dose$dose == 0])
treated <- subset(dose, dose > 0)
cubic <- lm(change ~ dose + I(dose^2) + I(dose^3), data = treated)

b <- coef(cubic)
slope <- b[2] + 2 * b[3] * treated$dose + 3 * b[4] * treated$dose^2
c(att = mean(fitted(cubic)) - base, acrt = mean(slope))
