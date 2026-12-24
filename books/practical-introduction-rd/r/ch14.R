# R reference for the randomization p-values of ch14, Table 8 (local
# randomization on the covariates), with the authors' own package rdlocrand.
# Follows original/CIT_2024_CUP/CIT_2024_CUP_discrete.R.
#
# Run from this folder after `python ../cit_data.py`:  Rscript ch14.R
suppressMessages({library(haven); library(rdlocrand)})
cache <- Sys.getenv("CIT_CACHE", file.path(Sys.getenv("HOME"), ".cache", "cit-data"))
data <- as.data.frame(read_dta(file.path(cache, "CIT_2024_CUP_discrete.dta")))
X <- data$X
covs <- c("hsgrade_pct", "totcredits_year1", "age_at_entry", "male", "bpl_north_america")
rows <- NULL
for (y in covs) {
  out <- rdrandinf(data[[y]], X, seed = 50, wl = -0.005, wr = 0.01, quietly = TRUE)
  rows <- rbind(rows, data.frame(id = paste0("sec14_8_tab_", y, "_rp"), term = "_scalar",
                                 b = out$p.value, se = NA))
}
write.csv(rows, "../parity/r_results/ch14.csv", row.names = FALSE, na = "", quote = FALSE)
