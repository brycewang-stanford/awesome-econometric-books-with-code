# Chapter 30. Off-Policy Evaluation
# https://brycewang-stanford.github.io/statspai-book/chapters/30-off-policy.html
# Run from the book's folder.
setwd("data/ch30")

# --- The four estimators ---
library(haven)

logs <- as.data.frame(read_dta("logs30.dta"))
rule_a <- with(logs, ifelse(new == 1, ifelse(score < 0.7, 1, 0),
                            ifelse(score < 0.45, 1, ifelse(score < 0.85, 2, 0))))
w <- (logs$action == rule_a) / logs$prob
n <- nrow(logs)

ips <- mean(w * logs$reward)
snips <- weighted.mean(logs$reward, w)
rbind(IPS = c(value = ips, se = sd(w * logs$reward) / sqrt(n)),
      SNIPS = c(snips, sqrt(sum(w^2 * (logs$reward - snips)^2)) / sum(w)))
