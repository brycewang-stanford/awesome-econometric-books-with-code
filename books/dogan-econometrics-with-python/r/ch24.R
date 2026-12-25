# R reference for the lasso of the very large case (sec24_8_vlarge_lasso): glmnet
# on the 2,059 predictors of the book. Six of them are exact linear combinations
# of others. scikit-learn (the book), glmnet and sp.shrinkage keep every column;
# Stata's lasso drops the six first. That is another lasso problem: its minimum is
# higher (penalised sum of squares 3,109,479 instead of 3,108,547), and
# scikit-learn on Stata's 2,053 columns gives Stata's numbers.
#
# The data are the files of dg_data.py. Run from this folder:  Rscript ch24.R
suppressMessages({library(haven); library(glmnet)})
glmnet.control(fdev = 0, devmax = 1)          # never leave the path early
cache <- Sys.getenv("DOGAN_CACHE", file.path(Sys.getenv("HOME"), ".cache", "dogan-data"))
d <- rbind(read_dta(file.path(cache, "ca_school_testscore_insample.dta")),
           read_dta(file.path(cache, "ca_school_testscore_outofsample.dta")))
ins <- seq_len(nrow(d)) <= 1966
cont <- c("str_s", "te_avgyr_s", "exp_1000_1999_d", "med_income_z", "frpm_frac_s",
  "ell_frac_s", "freem_frac_s", "enrollment_s", "fep_frac_s", "edi_s",
  "re_aian_frac_s", "re_asian_frac_s", "re_baa_frac_s", "re_fil_frac_s",
  "re_hl_frac_s", "re_hpi_frac_s", "re_tom_frac_s", "re_nr_frac_s", "te_fte_s",
  "te_1yr_frac_s", "te_2yr_frac_s", "te_tot_fte_rat_s", "exp_2000_2999_d",
  "exp_3000_3999_d", "exp_4000_4999_d", "exp_5000_5999_d", "exp_6000_6999_d",
  "exp_7000_7999_d", "exp_8000_8999_d", "expoc_1000_1999_d", "expoc_2000_2999_d",
  "expoc_3000_3999_d", "expoc_4000_4999_d", "expoc_5000_5999_d", "revoc_8010_8099_d",
  "revoc_8100_8299_d", "revoc_8300_8599_d", "revoc_8600_8799_d", "age_frac_5_17_z",
  "age_frac_18_24_z", "age_frac_25_34_z", "age_frac_35_44_z", "age_frac_45_54_z",
  "age_frac_55_64_z", "age_frac_65_74_z", "age_frac_75_older_z", "pop_1_older_z",
  "sex_frac_male_z", "ms_frac_now_married_z", "ms_frac_now_divorced_z",
  "ms_frac_now_widowed_z", "ed_frac_hs_z", "ed_frac_sc_z", "ed_frac_ba_z",
  "ed_frac_grd_z", "hs_frac_own_z", "moved_frac_samecounty_z",
  "moved_frac_difcounty_z", "moved_frac_difstate_z", "moved_frac_abroad_z")
binary <- c("charter_s", "yrcal_s", "unified_d", "la_unified_d", "sd_unified_d")
school <- c("str_s", "te_avgyr_s", "exp_1000_1999_d", "frpm_frac_s", "ell_frac_s",
  "freem_frac_s", "enrollment_s", "fep_frac_s", "edi_s", "re_aian_frac_s",
  "re_asian_frac_s", "re_baa_frac_s", "re_fil_frac_s", "re_hl_frac_s", "re_hpi_frac_s",
  "re_tom_frac_s", "re_nr_frac_s", "te_fte_s", "te_1yr_frac_s", "te_2yr_frac_s",
  "te_tot_fte_rat_s")
z <- function(v) (v - mean(v[ins])) / sd(v[ins])
col <- function(name) as.numeric(d[[name]])
X <- lapply(cont, function(a) z(col(a)))
for (i in seq_along(cont)) for (j in i:length(cont))
  if (!(i == 1 && j == 19)) X[[length(X) + 1]] <- z(col(cont[i]) * col(cont[j]))
X <- c(X, lapply(cont, function(a) z(col(a)^3)), lapply(binary, function(a) z(col(a))))
for (b in binary) for (s in school) X[[length(X) + 1]] <- z(col(b) * col(s))
X <- do.call(cbind, X)
stopifnot(ncol(X) == 2059)
y <- col("testscore")

# penalty * sum|b| added to the residual sum of squares, on regressors with unit
# standard deviation (divisor n - 1), in glmnet's scale
fit <- function(i, pen) {
  n <- length(i)
  f <- glmnet(X[i, ], y[i], lambda = pen / (2 * sqrt(n * (n - 1))), thresh = 1e-14, maxit = 1e8)
  stopifnot(length(f$lambda) == length(pen))
  f
}
Z <- X[ins, ]
top <- 2 * max(abs(crossprod(Z, y[ins] - mean(y[ins]))))
grid <- 10^seq(log10(top), log10(top) - 3, length.out = 100)[50:62]
fold <- c(rep(1:6, each = 197), rep(7:10, each = 196))      # np.array_split
sse <- 0
for (k in 1:10) {
  test <- which(fold == k)
  sse <- sse + colSums((y[test] - predict(fit(which(fold != k), grid), X[test, ]))^2)
}
cv <- sqrt(sse / 1966)
j <- which.min(cv)
f <- fit(which(ins), grid[j])
e <- y - predict(f, X)
val <- c(penalty = grid[j], nonzero = f$df, rmspe_in = sqrt(mean(e[ins]^2)),
         rmspe_oos = sqrt(mean(e[!ins]^2)), rmspe_cv = unname(cv[j]))
write.csv(data.frame(id = "sec24_8_vlarge_lasso", term = names(val), b = sprintf("%.15g", val), se = 0),
          "../parity/r_results/ch24.csv", row.names = FALSE, quote = FALSE)
print(val, digits = 12)
