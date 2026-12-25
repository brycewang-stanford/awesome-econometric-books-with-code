# R reference for ch03: the maximum-likelihood two-way error component model of
# Table 3.1 in lme4. Stata's mixed stops short on this likelihood, which is flat
# in the year variance, also with tighter tolerances ("convergence not achieved").
# Run from this folder after the data are cached (see ../README.md):  Rscript ch03.R
source("tight_lmer.R")
cache <- Sys.getenv("BALTAGI_CACHE", file.path(Sys.getenv("HOME"), ".cache", "baltagi-data"))
g <- read.csv(file.path(cache, "csv", "grunfeld.csv")); names(g) <- tolower(names(g))
m <- tight_lmer(invest ~ value + cap + (1 | firm) + (1 | year), g, REML = FALSE)
v <- VarCorr(m); print(v, comp = "Variance"); print(logLik(m), digits = 14)
write_rows(data.frame(id = "ex3_1_ml_var", term = c("firm", "year", "resid"),
                      b = c(v$firm[1], v$year[1], sigma(m)^2), se = 0), "../parity/r_results/ch03.csv")
