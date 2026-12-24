# R reference for the cross-validated bandwidth of example 5, with the book's
# own function np::npregbw. Follows original/causal_analysis_R_examples.R.
#
# Run from this folder after `python ../hca_data.py`:  Rscript ch03.R
suppressMessages(library(np))
options(np.messages = FALSE)
cache <- Sys.getenv("HCA_CACHE", file.path(Sys.getenv("HOME"), ".cache", "hca-data"))
marketing <- read.csv(file.path(cache, "csv", "marketing.csv"))
D <- marketing$newspaper
Y <- marketing$sales
# The book's call is npregbw(Y ~ D); tighter convergence than the default, so
# that the bandwidth is the minimiser itself.
print(npregbw(Y ~ D)$bw, digits = 10)
results <- npregbw(Y ~ D, ftol = 1e-15, tol = 1e-10, small = 1e-12)
rows <- data.frame(id = "ex3_5_bw", term = "_scalar", b = sprintf("%.15g", results$bw), se = "")
write.csv(rows, "../parity/r_results/ch03.csv", row.names = FALSE, quote = FALSE)
