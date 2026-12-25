# R reference for ch09_areal_data.py, section "Generalised moments": the book's
# own calls to sphet::spreg, and spatialreg::GMerrorsar, whose estimator is the
# default of sp.sem_gmm.
#
# Run from this folder after `python ../asdar_data.py`:  Rscript ch09.R
suppressMessages({library(spdep); library(spatialreg); library(sf); library(sphet)})
cache <- Sys.getenv("ASDAR_CACHE", file.path(Sys.getenv("HOME"), ".cache", "asdar-data"))
NY8 <- as.data.frame(st_drop_geometry(st_read(file.path(cache, "lat", "NY8_utm18.shp"), quiet = TRUE)))
NY_nb <- read.gal(file.path(cache, "lat", "NY_nb.gal"), region.id = as.character(as.numeric(row.names(NY8)) - 1))
NYlistwW <- nb2listw(NY_nb, style = "W")
f <- Z ~ PEXPOSURE + PCTAGE65P + PCTOWNHOME
terms <- c("_cons", "PEXPOSURE", "PCTAGE65P", "PCTOWNHOME")
rows <- list()
add <- function(id, b, se, n) {                            # the constant last, as in Stata
  o <- c(2:4, 1)
  rows[[length(rows) + 1]] <<- data.frame(id = id, term = c(terms[o], "_N"), b = c(b[o], n), se = c(se[o], NA))
}
spatial <- function(id, b, se) rows[[length(rows) + 1]] <<- data.frame(id = id, term = "spatial", b = b, se = se)

nyGMlag <- spreg(f, data = NY8, listw = NYlistwW, model = "lag", het = FALSE)
nyGMerr <- spreg(f, data = NY8, listw = NYlistwW, model = "error", het = FALSE,
                 control = list(rel.tol = 1e-15, x.tol = 1e-15, eval.max = 1000, iter.max = 1000))
for (m in list(list("ex9_26_gmlag", "rho", nyGMlag), list("ex9_27_gmerr", "lambda", nyGMerr))) {
  b <- as.numeric(coef(m[[3]])); se <- sqrt(diag(as.matrix(m[[3]]$var)))
  print(cbind(b, se), digits = 10)
  add(m[[1]], b, se, nrow(NY8))
  spatial(paste0(m[[1]], "_", m[[2]]), b[5], se[5])
}
gm <- GMerrorsar(f, data = NY8, listw = NYlistwW)
s <- summary(gm)$Coef
print(s, digits = 10); print(gm$lambda, digits = 12)
# estimates only: the standard errors are 0.07% larger than those of sp.sem_gmm
# (another estimate of the innovation variance)
rows[[length(rows) + 1]] <- data.frame(id = "ex9_27_gmerrorsar", term = c(terms, "lambda"),
                                       b = c(s[, 1], gm$lambda), se = 0)
rows <- do.call(rbind, rows)
rows$b <- sprintf("%.17g", rows$b); rows$se <- ifelse(is.na(rows$se), "", sprintf("%.17g", rows$se))
dir.create("../parity/r_results", showWarnings = FALSE)
write.csv(rows, "../parity/r_results/ch09.csv", row.names = FALSE, quote = FALSE)
cat("spatialreg", as.character(packageVersion("spatialreg")), "sphet", as.character(packageVersion("sphet")), "\n")
