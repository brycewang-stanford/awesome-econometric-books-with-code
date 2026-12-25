# R reference for the refits of ch18_synthetic_control.py (placebo states,
# leave-one-out, predictors up to 1984): the nested synthetic control at the
# global minimum over the predictor weights V, with MSCMT (Becker and Kloessner
# 2018, "Fast and reliable computation of generalized synthetic controls").
# The book uses Stata's synth, nested, whose search stops at local minima; its
# results are in ../stata/ch18_original.do. The main fit is compared with Stata
# (../stata/ch18.do); here it is only the basis of the ratios and p-values.
#
# MSCMT divides each predictor by its standard deviation, as synth does, and
# searches over all V with min(V)/max(V) >= 1e-8 by differential evolution. The
# search is random: every fit runs from 12 seeds and the smallest loss is
# kept. For a state inside the convex hull of the others' predictors any such V
# balances the predictors exactly, and the best of those weights solves a
# quadratic programme; it is solved with quadprog too and the lower loss kept.
#
# The tables follow the definitions in help synth2: the donor pool of a placebo
# state keeps California, the p-values leave out states whose pre-1989 MSPE is
# above twice California's, and leave-one-out drops each donor with a positive
# weight.
#
# Run from this folder after `python ../cq_data.py`:  Rscript ch18.R
suppressPackageStartupMessages({library(haven); library(MSCMT); library(quadprog)})
cache <- Sys.getenv("CQ2E_CACHE", file.path(Sys.getenv("HOME"), ".cache", "cq2e-data"))
d <- as.data.frame(zap_labels(read_dta(file.path(cache, "synth_smoking.dta"))))
years <- sort(unique(d$year)); states <- sort(unique(d$state)); nm <- as.character(states)
wide <- function(v) { m <- matrix(NA, length(years), length(states), dimnames = list(years, nm))
  m[cbind(match(d$year, years), match(d$state, states))] <- d[[v]]; m }
Y <- wide("cigsale")
predictors <- function(xperiod, lags) {
  avg <- sapply(c("lnincome", "age15to24", "retprice", "beer"),
                function(v) colMeans(wide(v)[as.character(xperiod), ], na.rm = TRUE))
  cbind(avg, t(Y[as.character(lags), ]))
}

fit <- function(X, unit, pool, before) {             # names of the units, first treated year
  K <- ncol(X); all <- c(unit, pool); T0 <- sum(years < before)
  dat <- list(y = Y[, all])
  for (k in 1:K) dat[[paste0("x", k)]] <- matrix(X[all, k], 1, dimnames = list("1970", all))
  tp <- matrix(1970, 2, K, dimnames = list(NULL, paste0("x", 1:K)))
  best <- NULL
  for (seed in 1:12) {
    r <- mscmt(dat, treatment.identifier = unit, controls.identifier = pool,
               times.dep = cbind(y = c(1970, before - 1)), times.pred = tp, agg.fns = rep("id", K),
               seed = seed, verbose = FALSE, outer.opar = list(nG = 5000, waitgen = 300))
    if (is.null(best) || r$loss.v < best$loss.v) best <- r
  }
  w <- setNames(rep(0, length(pool)), pool); w[names(best$w)] <- best$w
  v <- if (is.matrix(best$v)) best$v[, 1] else best$v
  E <- (Y[, pool] - Y[, unit])[1:T0, ]; s <- apply(X[all, ], 2, sd)
  D <- (t(X[pool, ]) - X[unit, ]) / s; J <- length(pool)
  qp <- tryCatch(solve.QP(crossprod(E) + diag(1e-9, J), rep(0, J), cbind(1, t(D), diag(J)),
                          c(1, rep(0, K + J)), meq = K + 1)$solution, error = function(e) NULL)
  hull <- !is.null(qp) && max(abs(D %*% qp)) < 1e-8
  loss <- c(mean((E %*% w)^2), if (hull) mean((E %*% qp)^2))
  if (hull && loss[2] < loss[1]) w <- setNames(pmax(qp, 0), pool)
  cat(sprintf("%s before %d: RMSPE %.8f%s\n", unit, before, sqrt(min(loss)),
              if (hull) sprintf(" (inside the hull; MSCMT %.8f)", sqrt(loss[1])) else ""))
  list(w = w, v = v / sum(v), gap = drop(Y[, unit] - Y[, pool] %*% w))
}
rows <- NULL
put <- function(id, term, b) rows <<- rbind(rows, data.frame(id = id, term = term, b = unname(b), se = 0))
table_out <- function(id, m) for (i in seq_len(nrow(m))) put(id, sprintf("r%dc%d", i, seq_len(ncol(m))), m[i, ])
others <- setdiff(nm, "3"); pre <- years < 1989
stats <- function(id, f) put(id, c("att", "rmse", "r2"),
  c(mean(f$gap[!pre]), sqrt(mean(f$gap[pre]^2)), 1 - sum(f$gap[pre]^2) / sum((Y[pre, "3"] - mean(Y[pre, "3"]))^2)))

# main fit
X <- predictors(1980:1988, c(1988, 1980, 1975))
main <- fit(X, "3", others, 1989)
# in-space placebos
gaps <- cbind("3" = main$gap, sapply(others, function(u) fit(X, u, setdiff(nm, u), 1989)$gap))
mspe <- cbind(colMeans(gaps[pre, ]^2), colMeans(gaps[!pre, ]^2))
mspe <- cbind(mspe, mspe[, 2] / mspe[, 1], mspe[, 1] / mspe[1, 1])
table_out("sec18_2_mspe", mspe)
g <- gaps[!pre, mspe[, 4] <= 2]
table_out("sec18_2_pval", cbind(g[, 1], rowMeans(abs(g) >= abs(g[, 1])), rowMeans(g >= g[, 1]), rowMeans(g <= g[, 1])))

# leave-one-out
used <- names(main$w)[main$w >= 0.0005]
loo <- sapply(used, function(u) fit(X, "3", setdiff(others, u), 1989)$gap)[!pre, ]
for (i in seq_len(nrow(loo))) put("sec18_2_loo", paste0(c("min", "max"), i), range(loo[i, ]))

# predictors up to 1984
s3 <- fit(predictors(1980:1984, c(1980, 1975)), "3", others, 1989)
stats("sec18_3_fit", s3)
w3 <- sort(s3$w[s3$w >= 0.0005], decreasing = TRUE)
put("sec18_3_w", paste0("w", names(w3)), w3)

rows$b <- sprintf("%.17g", rows$b)
write.csv(rows, "../parity/r_results/ch18.csv", row.names = FALSE, quote = FALSE)
