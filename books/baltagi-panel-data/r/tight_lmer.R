# lmer() run to the maximum: lme4's deviance function, minimised by bobyqa and
# then by Newton steps with numerical derivatives (numDeriv). On a flat
# likelihood a default stopping rule leaves 1e-4 in the variances.
suppressMessages({library(lme4); library(numDeriv)})
tight_lmer <- function(formula, data, REML) {
  lf <- lFormula(formula, data = data, REML = REML,
                 control = lmerControl(check.conv.singular = "ignore"))
  dev <- do.call(mkLmerDevfun, lf)
  # several starts: a random-slope likelihood can have a local maximum on the boundary
  opt <- NULL
  for (s in c(1, 0.3, 0.1)) for (off in c(0, s)) {
    o <- optimizeLmer(dev, start = ifelse(lf$reTrms$theta == 0, off, s),
                      optimizer = "bobyqa", control = list(rhoend = 1e-9, maxfun = 1e5))
    if (is.null(opt) || o$fval < opt$fval) opt <- o
  }
  th <- opt$par
  interior <- all(abs(th[lf$reTrms$lower == 0]) > 1e-6)
  if (interior) for (i in 1:8) {
    step <- solve(hessian(dev, th), grad(dev, th))
    if (dev(th - step) > dev(th) + 1e-9) break
    th <- th - step
    if (max(abs(step)) < 1e-10) break
  }
  opt$par <- th; opt$fval <- dev(th)
  mkMerMod(environment(dev), opt, lf$reTrms, fr = lf$fr)
}
write_rows <- function(rows, file) {
  rows$b <- sprintf("%.17g", rows$b)
  rows$se <- ifelse(is.na(rows$se), "", sprintf("%.17g", rows$se))
  write.csv(rows, file, row.names = FALSE, quote = FALSE)
}
