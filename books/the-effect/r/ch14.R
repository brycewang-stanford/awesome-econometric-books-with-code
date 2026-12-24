# R reference for N of the weighted regression after coarsened exact matching
# (14.4.1). Stata's `regress [iweight = cem_weights]` truncates the sum of the
# weights to an integer; `lm` counts the matched rows. The bins are those of
# the do-file's `cem` call, not the six per variable of the book's R code:
# Sturges' rule gives 14, which Stata's cem uses as the number of cut points,
# i.e. 13 bins; leg_democrat is not split.
#
# Run from this folder after `python ../effect_data.py`:  Rscript ch14.R
suppressMessages({library(haven); library(MatchIt)})
cache <- Sys.getenv("EFFECT_CACHE", file.path(Sys.getenv("HOME"), ".cache", "effect-data"))
d <- as.data.frame(zap_labels(read_dta(file.path(cache, "black_politicians.dta"))))
m <- matchit(leg_black ~ medianhhincom + blackpercent, data = d, method = "cem",
             cutpoints = list(medianhhincom = 13, blackpercent = 13), estimand = "ATT")
print(summary(m)$nn)
d$w <- m$weights
fit <- lm(responded ~ leg_black, data = d[d$w > 0, ], weights = w)
tab <- coef(summary(fit))
rows <- data.frame(id = "ex14_3_cem_reg", term = c("_cons", "leg_black"),
                   b = sprintf("%.15g", tab[, 1]), se = sprintf("%.15g", tab[, 2]))
rows <- rbind(rows, data.frame(id = "ex14_3_cem_reg", term = "_N", b = nobs(fit), se = ""))
write.csv(rows, "../parity/r_results/ch14.csv", row.names = FALSE, quote = FALSE)
