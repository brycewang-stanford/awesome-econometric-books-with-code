# R reference for the randomization p-values of ch12, Table 2 (falsification
# test on the covariates), with the authors' own package rdlocrand. Follows
# original/CIT_2024_CUP/CIT_2024_CUP_locrand.R.
#
# Run from this folder after `python ../cit_data.py`:  Rscript ch12.R
suppressMessages({library(haven); library(rdlocrand)})
cache <- Sys.getenv("CIT_CACHE", file.path(Sys.getenv("HOME"), ".cache", "cit-data"))
data <- as.data.frame(read_dta(file.path(cache, "CIT_2024_CUP_locrand.dta")))
X <- data$X
covs <- c("presdemvoteshlag1", "demvoteshlag1", "demvoteshlag2", "demwinprv1",
          "demwinprv2", "dmidterm", "dpresdem", "dopen")
rows <- NULL
for (y in covs) {
  out <- rdrandinf(data[[y]], X, seed = 50, wl = -0.7652, wr = 0.7652, quietly = TRUE)
  rows <- rbind(rows, data.frame(id = paste0("sec12_2_tab_", y, "_rp"), term = "_scalar",
                                 b = out$p.value, se = NA))
}
write.csv(rows, "../parity/r_results/ch12.csv", row.names = FALSE, na = "", quote = FALSE)
