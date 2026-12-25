# R reference for ch09_crossed.py: the crossed models of sections 9.3 and 9.7 in
# lme4. Stata's mixed stops short on these flat REML likelihoods (var(yr) has a
# standard error several times its size).
# Run from this folder after `python ../rh_data.py`:  Rscript ch09.R
source("tight_lmer.R")
cache <- Sys.getenv("MLMUS4_CACHE", file.path(Sys.getenv("HOME"), ".cache", "mlmus4"))
rd <- function(f) as.data.frame(haven::zap_labels(haven::read_dta(file.path(cache, f))))
m <- tight_lmer(I ~ F + C + (1 | fn) + (1 | yr), rd("grunfeld.dta"), REML = TRUE)
v <- VarCorr(m); print(v, comp = "Variance"); print(logLik(m), digits = 14)
rows <- data.frame(id = "sec9_3_crossed_vc", term = c("v_fn", "v_yr", "ve", "ll"),
                   b = c(v$fn[1], v$yr[1], sigma(m)^2, logLik(m)), se = 0)
d <- rd("fife.dta"); d$comb <- interaction(d$sid, d$pid, drop = TRUE)
m <- tight_lmer(attain ~ 1 + (1 | sid) + (1 | pid) + (1 | comb), d, REML = TRUE)
v <- VarCorr(m); print(v, comp = "Variance"); print(logLik(m), digits = 14)
rows <- rbind(rows, data.frame(id = "sec9_7_interaction_vc", term = c("v_sid", "v_pid", "v_comb", "ve", "ll"),
                               b = c(v$sid[1], v$pid[1], v$comb[1], sigma(m)^2, logLik(m)), se = 0))
write_rows(rows, "../parity/r_results/ch09.csv")
