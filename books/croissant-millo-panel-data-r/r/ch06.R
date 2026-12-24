# R reference for the Amemiya-MaCurdy fit of example 6-3 (`ht2am` in the
# book), with the authors' own package plm. Follows original/Codes/Ch6.R.
# Stata's `xthtaylor, amacurdy` uses another definition; see ch06_endogeneity.py.
#
# Run from this folder after `python ../cm_data.py`:  Rscript ch06.R
suppressMessages(library(plm))
cache <- Sys.getenv("PDER_CACHE", file.path(Sys.getenv("HOME"), ".cache", "pder-data"))
load(file.path(cache, "TradeEU.rda"))
ht1 <- plm(trade ~ gdp + dist + rer + rlf + sim + cee + emu + bor + lan |
             rer + dist + bor | gdp + rlf + sim + cee + emu + lan,
           data = TradeEU, model = "random", index = c("pair", "year"),
           inst.method = "baltagi", random.method = "ht")
ht2 <- update(ht1, trade ~ gdp + dist + rer + rlf + sim + cee + emu + bor + lan |
                rer + gdp + rlf + dist + bor | sim + cee + emu + lan)
ht2am <- update(ht2, inst.method = "am")
tab <- coef(summary(ht2am))
rows <- data.frame(id = "ex6_3_ht2am", term = sub("(Intercept)", "_cons", rownames(tab), fixed = TRUE),
                   b = sprintf("%.15g", tab[, 1]), se = sprintf("%.15g", tab[, 2]))
rows <- rbind(rows, data.frame(id = "ex6_3_ht2am", term = "_N", b = nobs(ht2am), se = ""))
write.csv(rows, "../parity/r_results/ch06.csv", row.names = FALSE, quote = FALSE)
