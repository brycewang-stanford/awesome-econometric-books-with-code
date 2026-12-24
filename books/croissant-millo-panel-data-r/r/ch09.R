# R reference for the pooled CCE of example 9-7 (`ccep.rds` in the book),
# with the authors' own package plm. Follows original/Codes/Ch9.R.
# Stata's `xtdcce2` scales the variance of an unbalanced panel in another way;
# see ch09_heterogeneity.py.
#
# Run from this folder after `python ../cm_data.py`:  Rscript ch09.R
suppressMessages(library(plm))
cache <- Sys.getenv("PDER_CACHE", file.path(Sys.getenv("HOME"), ".cache", "pder-data"))
load(file.path(cache, "RDSpillovers.rda"))
fm.rds <- lny ~ lnl + lnk + lnrd
ccep.rds <- pcce(fm.rds, RDSpillovers, model = "p")
tab <- summary(ccep.rds)$CoefTable
rows <- data.frame(id = "ex9_7_ccep", term = rownames(tab),
                   b = sprintf("%.15g", tab[, 1]), se = sprintf("%.15g", tab[, 2]))
rows <- rbind(rows, data.frame(id = "ex9_7_ccep", term = "_N", b = nobs(ccep.rds), se = ""))
write.csv(rows, "../parity/r_results/ch09.csv", row.names = FALSE, quote = FALSE)
