# R reference for the simple aggregation of the Callaway-Sant'Anna estimates
# (Chapter 8). Stata's `estat simple` after csdid leaves out the ATT(g, t) cells
# whose estimate is exactly zero; one post-treatment cell is exactly zero in these
# data (downloads are integers). R's `aggte` averages every post-treatment cell.
#
# Run from this folder after `python ../cip_data.py`:  Rscript ch08.R
suppressMessages(library(did))
cache <- Sys.getenv("FACURE_CIP_CACHE", file.path(Sys.getenv("HOME"), ".cache", "facure-cip-data"))
d <- read.csv(file.path(cache, "offline_mkt_staggered.csv"))
d <- d[d$region == "W", ]
start <- as.Date("2021-05-01")
d$t <- as.integer(as.Date(d$date) - start) + 1
d$g <- ifelse(d$cohort > "2050", 0, as.integer(as.Date(d$cohort) - start) + 1)
d$id <- as.integer(factor(d$city))
fit <- att_gt("downloads", tname = "t", idname = "id", gname = "g", data = d,
              control_group = "nevertreated", est_method = "dr", bstrap = FALSE, cband = FALSE)
agg <- aggte(fit, type = "simple", bstrap = FALSE, cband = FALSE)
rows <- data.frame(id = "ex8_23", term = "treated:post",
                   b = sprintf("%.17g", agg$overall.att), se = sprintf("%.17g", agg$overall.se))
write.csv(rows, "../parity/r_results/ch08.csv", row.names = FALSE, quote = FALSE)
print(rows); print(c(cells = length(fit$att), post = sum(fit$t >= fit$group), zero = sum(fit$att[fit$t >= fit$group] == 0)))
