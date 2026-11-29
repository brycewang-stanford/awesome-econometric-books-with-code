* Chapter 20: duration analysis.
clear all
do wcs_setup.do
parity_open ch20

* Example 20.5  Weibull model of recidivism (proportional hazard form)
use "$wcs/recid", clear
stset durat, failure(cens = 0)
streg workprg priors tserved felon alcohol drugs black married educ age, dist(weibull) nohr
pex ex20_5, eq(_t)
psc ex20_5_p e(aux_p)
psc ex20_5_ll e(ll)

parity_close
