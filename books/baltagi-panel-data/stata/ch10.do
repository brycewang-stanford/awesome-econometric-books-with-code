* Baltagi, Chapter 10: count panel data (Hall, Griliches and Hausman patents).
clear all
do bal_setup.do
parity_open ch10

import delimited using "$csv/patents.csv", clear asdouble
xtset obsno year
local x logr logr1 logr2 logr3 logr4 logr5 dyear2 dyear3 dyear4 dyear5

* Table 10.1: Poisson fixed effects (conditional likelihood)
quietly xtpoisson pat `x', fe
pex ex10_1
pex ex10_1_fepois
* Table 10.2: negative binomial fixed effects (Hausman, Hall and Griliches)
quietly xtnbreg pat `x', fe
pex ex10_2
psc ex10_2_ll e(ll)
* Table 10.3: Poisson with gamma random effects
quietly xtpoisson pat `x' logk scisect, re
pex ex10_3
pnum ex10_3_lnalpha ln_alpha _b[/lnalpha] ln_alpha_se _se[/lnalpha]
psc ex10_3_ll e(ll)
* Table 10.4: negative binomial random effects
quietly xtnbreg pat `x' logk scisect, re
pxall ex10_4
psc ex10_4_ll e(ll)

parity_close
