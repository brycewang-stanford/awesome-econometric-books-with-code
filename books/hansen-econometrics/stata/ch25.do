* Hansen, Econometrics, Chapter 25: binary choice -- Stata reference run of
* chapter25.do.
clear all
do hansen_setup.do
parity_open ch25

use "$h/cps09mar", clear
keep if female == 0
keep if age <= 35
gen married = (marital <= 4)
gen black = (race == 2)
gen asian = (race == 4)
gen NE = (region == 1)

logit married age education black asian hisp i.region, robust
pex sec25_6_logit
margins, dydx(*)
pmg sec25_6_logit_ame
probit married age education black asian hisp i.region, robust
pex sec25_6_probit
margins, dydx(*)
pmg sec25_6_probit_ame

parity_close
