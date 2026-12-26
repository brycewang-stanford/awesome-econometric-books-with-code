# Chapter 10. The Target Trial
# https://brycewang-stanford.github.io/statspai-book/chapters/10-target-trial.html
# Run from the book's folder.
setwd("data/ch10")

# --- The emulation ---
library(haven)
library(fixest)

nh <- read_dta("nhefs10.dta")
covs <- grep("^(sex|race|age|age_sq|wt71|wt71_sq|smoke.*|education_.*|exercise_.*|active_.*)$",
             names(nh), value = TRUE)
ps <- fitted(glm(reformulate(covs, "qsmk"), data = nh, family = binomial))
nh$sw <- ifelse(nh$qsmk == 1, mean(nh$qsmk) / ps, (1 - mean(nh$qsmk)) / (1 - ps))
summary(nh$sw)
feols(wt82_71 ~ qsmk, data = nh, weights = ~sw, vcov = "HC1")

# --- Clone-censor-weight on the cohort ---
long <- as.data.frame(read_dta("long.dta"))
long <- long[order(long$id, long$month), ]

arm_risk <- function(deviates, can_leave) {
  d <- long
  d$deviates <- deviates(d)
  # keep a clone up to and including the month it deviates
  d <- d[ave(d$deviates, d$id, FUN = cumsum) - d$deviates == 0, ]
  # probability of staying, by frailty, in the months in which a clone can leave
  at_risk <- can_leave(d)
  d$p_stay <- 1
  stay <- glm(1 - deviates ~ factor(frail), data = d[at_risk, ], family = binomial)
  d$p_stay[at_risk] <- fitted(stay)
  d$w <- ave(1 / d$p_stay, d$id, FUN = cumprod)
  d <- d[d$deviates == 0, ]
  # monthly hazards, then the 24-month risk
  plain <- tapply(d$event, d$month, mean)
  weighted <- tapply(d$w * d$event, d$month, sum) / tapply(d$w, d$month, sum)
  c(plain = 1 - prod(1 - plain), weighted = 1 - prod(1 - weighted))
}

rbind(
  "never start" = arm_risk(function(d) as.integer(d$on == 1),
                           function(d) rep(TRUE, nrow(d))),
  "start within 6 months" = arm_risk(function(d) as.integer(d$month >= 5 & d$on == 0),
                                     function(d) d$month == 5))

# --- In Stata and in R: splitting the follow-up ---
library(survival)

cohort <- as.data.frame(read_dta("cohort.dta"))
aggregate(cbind(risk = died) ~ ever, data = cohort, FUN = mean)

# tmerge cuts each record at the month the drug starts
split <- tmerge(cohort, cohort, id = id, death = event(fu, died), post = tdc(start))
nrow(split) - nrow(cohort)  # records created
by_drug <- aggregate(cbind(death, months = tstop - tstart) ~ post, data = split, FUN = sum)
transform(by_drug, rate_per_100 = 100 * death / months)
