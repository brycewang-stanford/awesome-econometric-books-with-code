# R reference for ch08_three_level.py: the three-level random-coefficient model
# of section 8.13 in lme4. Stata's mixed stops short on this flat REML
# likelihood, also with tighter tolerances (at the same estimates).
# Run from this folder after `python ../rh_data.py`:  Rscript ch08.R
source("tight_lmer.R")
cache <- Sys.getenv("MLMUS4_CACHE", file.path(Sys.getenv("HOME"), ".cache", "mlmus4"))
k <- as.data.frame(haven::zap_labels(haven::read_dta(file.path(cache, "kenya.dta"))))
k$treatment <- factor(k$treatment, levels = c(4, 1, 2, 3))
m <- tight_lmer(ravens ~ treatment * relyear + age_at_time0 + boy + (1 | schoolid) + (relyear | id),
                k, REML = TRUE)
print(summary(m, correlation = FALSE)); print(logLik(m), digits = 14)
v <- VarCorr(m)
rows <- data.frame(id = "sec8_13_rc_vc", term = c("v3", "v_slope", "v_cons", "cov", "ve"),
                   b = c(v$schoolid[1, 1], v$id[2, 2], v$id[1, 1], v$id[1, 2], sigma(m)^2), se = 0)
write_rows(rows, "../parity/r_results/ch08.csv")
