# R reference for ch04_eda.py: the Shapiro-Wilk tests with the book's own
# function, shapiro.test(), as in original/EDA.R. Stata's swilk approximates the
# coefficients of the statistic in another way, so W differs in the fifth digit
# at n = 1859 and 2000 (the Stata values are in ../parity/stata_results/ch04.csv).
#
# Run from this folder after `python ../sd_data.py`:  Rscript ch04.R
cache <- Sys.getenv("SDAFE_CACHE", file.path(Sys.getenv("HOME"), ".cache", "sdafe-data"))
rows <- list()
add <- function(id, term, b) rows[[length(rows) + 1]] <<- data.frame(id = id, term = term, b = sprintf("%.17g", b), se = 0)
logR <- apply(log(read.csv(file.path(cache, "csv", "EuStockMarkets.csv"))[, c("DAX", "SMI", "CAC", "FTSE")]), 2, diff)
for (k in colnames(logR)) {
  s <- shapiro.test(logR[, k])
  add("ex4_1_swilk", paste0(c("W_", "p_"), k), c(s$statistic, s$p.value))
}
ford <- read.csv(file.path(cache, "csv", "ford.csv"))$FORD
s <- shapiro.test(ford)
add("ex4_2_ford", c("mean", "median", "sd", "W", "p"), c(mean(ford), median(ford), sd(ford), s$statistic, s$p.value))
rows <- do.call(rbind, rows)
print(rows)
write.csv(rows, "../parity/r_results/ch04.csv", row.names = FALSE, quote = FALSE)
