# R reference for ex18_5_fa of ch18 (four-factor maximum-likelihood factor
# analysis of the equity funds), with the book's own function, factanal().
# Follows original/factor.R, which calls factanal(equityFunds[, 2:9], 4).
#
# factanal() keeps every uniqueness at or above 0.005; Stata's factor, ml has
# no such bound, and here two uniquenesses sit on it, so the two programs
# maximise over different regions. The likelihood has several maxima:
# factanal's single default start stops at a worse one (criterion 0.01211),
# so the best of 50 random starts is kept (0.00837).
#
# Run from this folder after `python ../sd_data.py`:  Rscript ch18.R
cache <- Sys.getenv("SDAFE_CACHE", file.path(Sys.getenv("HOME"), ".cache", "sdafe-data"))
X <- read.csv(file.path(cache, "csv", "equityFunds.csv"))[, 2:9]
one <- factanal(X, 4)
set.seed(1)
fa <- factanal(X, 4, nstart = 50, control = list(opt = list(factr = 10, pgtol = 0)))
cat("criterion: one start", one$criteria["objective"], " best of 50", fa$criteria["objective"], "\n")
rows <- data.frame(id = "ex18_5_fa", term = paste0("psi_", names(fa$uniquenesses)),
                   b = format(unname(fa$uniquenesses), digits = 15), se = 0)
write.csv(rows, "../parity/r_results/ch18.csv", row.names = FALSE, na = "", quote = FALSE)
