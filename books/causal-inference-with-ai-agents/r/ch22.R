# Chapter 22. Panel Data and Fixed Effects
# https://brycewang-stanford.github.io/statspai-book/chapters/22-panel-data.html
# Run from the book's folder.
setwd("data/ch22")

# --- A real panel: 257 providers, four sessions each ---
library(haven)

sasp <- as.data.frame(read_dta("sasp22.dta"))
spread <- function(v) {
  between <- ave(sasp[[v]], sasp$id)
  c(overall = sd(sasp[[v]]), between = sd(between[!duplicated(sasp$id)]),
    within = sd(sasp[[v]] - between))
}
round(t(sapply(c("lnw", "unsafe", "schooling"), spread)), 7)

# --- Workers, firms and years ---
library(fixest)

jobs <- as.data.frame(read_dta("jobs22.dta"))
feols(lwage ~ training | worker + firm + year, data = jobs, cluster = ~worker,
      fixef.rm = "singleton")
feols(lnw ~ unsafe + llength + reg | id, data = sasp, cluster = ~id)

# --- The Hausman test ---
library(plm)

panel <- pdata.frame(sasp, index = c("id", "session"))
fe <- plm(lnw ~ unsafe + llength + reg, data = panel, model = "within")
re <- plm(lnw ~ unsafe + llength + reg, data = panel, model = "random")
re$ercomp$theta
round(cbind(fe = coef(fe), re = coef(re)[-1]), 7)
phtest(fe, re)

# --- Asking the agent, and where agents go wrong: fixed effects that absorb the treatment ---
castle <- as.data.frame(read_dta("castle22.dta"))
castle$ever <- as.integer(!is.na(castle$effyear))
lsdv <- lm(l_homicide ~ ever + factor(sid), data = castle)
summary(lsdv)$coefficients["ever", ]
names(which(is.na(coef(lsdv))))

tryCatch(feols(l_homicide ~ ever | sid + year, data = castle),
         error = function(e) cat(conditionMessage(e), "\n"))
