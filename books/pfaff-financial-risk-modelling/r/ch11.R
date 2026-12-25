# R reference for ch11_diversification.py: Kendall's tau of the 457 stocks with the
# index, and what follows from it, with the book's own code (Listing 11.3,
# original/inst/BookEx/C11R3.R). Stata's ktau counts returns of S70 and S80 that
# differ by about 1e-14 as ties in the score but not in the denominator of tau-b,
# so its tau is off by 3e-5 there.
#
# Run from this folder after `python ../frapo_data.py`:  Rscript ch11.R
cache <- Sys.getenv("FRAPO_CACHE", file.path(Sys.getenv("HOME"), ".cache", "frapo-data"))
load(file.path(cache, "INDTRACK6.rda"))
returns <- function(x) (x[-1] / x[-length(x)] - 1) * 100      # FRAPO's returnseries(method = "discrete")
RM <- returns(INDTRACK6[1:260, 1])
RA <- apply(INDTRACK6[1:260, -1], 2, returns)
Tau <- apply(RA, 2, function(x) cor(x, RM, method = "kendall"))
ThetaC <- 2 * Tau / (1 - Tau)                                 # copClayton@iTau
LambdaL <- 2^(-1 / ThetaC)                                    # copClayton@lambdaL
IdxTD <- LambdaL < median(LambdaL)
WTD <- -1 * log(LambdaL[IdxTD])
WTD <- WTD / sum(WTD) * 100
row <- function(id, v) data.frame(id = id, term = names(v), b = sprintf("%.17g", v), se = 0)
rows <- rbind(row("ex11_3_tau", Tau), row("ex11_3_lambda", LambdaL), row("ex11_3_wtd", WTD))
print(summary(Tau)); print(length(WTD))
write.csv(rows, "../parity/r_results/ch11.csv", row.names = FALSE, quote = FALSE)
