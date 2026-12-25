# R reference for ch12_mrp.py: the book's own glmmTMB fit and its predictions
# (original/r/mrp.R). Stata's melogit does not find the maximum of this
# likelihood from its own starting values (see stata/ch12.do).
#
# Run from this folder after `python ../m2m_data.py`:  Rscript ch12.R
suppressMessages({library(glmmTMB); library(marginaleffects)})
cache <- Sys.getenv("M2M_CACHE", file.path(Sys.getenv("HOME"), ".cache", "m2m-data"))
survey <- read.csv(file.path(cache, "ces_survey.csv"))
survey$age <- factor(survey$age, levels = sort(unique(survey$age)))
survey$education <- factor(survey$education, levels = c("No HS", "High school", "Some college",
                                                        "2 year", "4 year", "Post grad"))
stopifnot(!anyNA(survey$education))
survey$gender <- factor(survey$gender, levels = c("Man", "Woman"))
survey$state <- factor(survey$state)
mod <- glmmTMB(defund ~ age + education + military + gender + (1 + gender | state),
               family = binomial, data = survey)
# nlminb stops with a gradient of 5e-4, 1e-6 short in the coefficients. The
# correlation is at its boundary (1): its parameter is held fixed, and the
# others are moved to the maximum by Newton steps. The refit starts there.
p <- mod$fit$par; free <- seq_len(length(p) - 1)
for (i in 1:6) {
  step <- solve(optimHess(p, mod$obj$fn, mod$obj$gr)[free, free], mod$obj$gr(p)[free])
  p[free] <- p[free] - step
}
cat("largest gradient after the Newton steps:", max(abs(mod$obj$gr(p)[free])), "\n")
mod <- update(mod, start = list(beta = unname(p[names(p) == "beta"]), theta = unname(p[names(p) == "theta"])))
print(summary(mod))
print(logLik(mod), digits = 12)
co <- summary(mod)$coefficients$cond
co <- co[c(2:nrow(co), 1), ]                              # the constant last, as in Stata
rows <- data.frame(id = "sec12_2_melogit", term = c(gsub("[^A-Za-z0-9]", "", rownames(co))[-nrow(co)], "_cons"),
                   b = co[, 1], se = co[, 2])
rows <- rbind(rows, data.frame(id = "sec12_2_melogit", term = "_N", b = nobs(mod), se = NA))
g <- datagrid(model = mod, state = c("CA", "AL"), gender = "Man", military = 0,
              education = "4 year", age = "50-59")
p <- predictions(mod, newdata = g)                        # state effects included
p <- p[match(c("CA", "AL"), p$state), ]
print(p)
rows <- rbind(rows, data.frame(id = "sec12_2_pred", term = as.character(p$state), b = p$estimate, se = 0))
q <- predictions(mod, newdata = g, re.form = NA)          # state effects at zero
print(q)
rows <- rbind(rows, data.frame(id = "sec12_2_pred_fixed", term = paste0("r", 1:2), b = q$estimate, se = q$std.error))
rows$b <- sprintf("%.17g", rows$b); rows$se <- ifelse(is.na(rows$se), "", sprintf("%.17g", rows$se))
write.csv(rows, "../parity/r_results/ch12.csv", row.names = FALSE, quote = FALSE)
