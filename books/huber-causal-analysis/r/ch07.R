# R reference for example 41 (changes-in-changes), with the book's own
# package qte. Follows original/causal_analysis_R_examples.R; since qte 2.0
# the book's CiC() is called cic() and takes the year the group is treated
# (gname), which gives the same estimate of the average effect.
#
# Run from this folder after `python ../hca_data.py`:  Rscript ch07.R
suppressMessages(library(qte))
cache <- Sys.getenv("HCA_CACHE", file.path(Sys.getenv("HOME"), ".cache", "hca-data"))
kielmc <- read.csv(file.path(cache, "csv", "kielmc.csv"))
kielmc$gname <- ifelse(kielmc$nearinc == 1, 1981, 0)
set.seed(1)  # bootstrap standard errors only; they are not exported
cic1 <- cic(yname = "rprice", gname = "gname", tname = "year", data = kielmc, panel = FALSE,
            control_group = "nevertreated", gt_type = "att", biters = 10)
cicq <- cic(yname = "rprice", gname = "gname", tname = "year", data = kielmc, panel = FALSE,
            control_group = "nevertreated", gt_type = "qtt", probs = seq(0.05, 0.95, 0.05), biters = 10)
rows <- data.frame(id = "ex7_41",
                   term = c("continuous_mean", paste0("continuous_q", round(100 * cicq$overall$probs))),
                   b = sprintf("%.15g", c(cic1$attgt_results$att, cicq$overall$qtt)), se = 0)
print(rows)
write.csv(rows, "../parity/r_results/ch07.csv", row.names = FALSE, quote = FALSE)
