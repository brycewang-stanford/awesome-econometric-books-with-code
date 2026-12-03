set more off
capture log close
log using var-3, replace
use ${ITSUS_DATA}/varexample, clear
program drop _all
set rmsg on
// You must have Stata 12 or later to use -varbench-.
varbench inflation unrate fedfunds, lags(1 2 3 4) start(tq(2002q1))
drop if year(dofq(date))<1985
varbench inflation unrate fedfunds, lags(1 2 3 4) start(tq(2002q1))
set rmsg off
set trace off
log close
