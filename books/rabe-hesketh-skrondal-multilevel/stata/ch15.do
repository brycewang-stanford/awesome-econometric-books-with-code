* Chapter 15 -- Continuous-time survival (divorce, angina)
* Reference run for ch15_continuous_time_survival.py; after the book's ch15.do.
do rh_setup
parity_open ch15
use "$ml/divorce", clear
generate mixrace = (heblack & !sheblack) | (sheblack & !heblack)
generate hedropout = hiseduc < 12
generate hecollege = hiseduc >= 16 if !missing(hiseduc)
generate heolder = agediff > 10 if !missing(agediff)
generate sheolder = agediff < -10
local X heblack mixrace hedropout hecollege heolder sheolder
stset dur, failure(divorce) id(id)

* 15.4.2 Cox regression (Breslow ties, Stata's default)
stcox `X'
pex sec15_4_cox
* 15.5.1 Log-normal accelerated failure time model
streg `X', distribution(lognormal) time
pex sec15_5_lognormal
pnum sec15_5_lognormal_ll ll e(ll)

* 15.4.1 Piecewise exponential model
stsplit interval, at(1,5,9,15,25)
streg ibn.interval, distribution(exponential) noconstant
pex sec15_4_pwexp_base
streg ibn.interval `X', distribution(exponential) noconstant
pex sec15_4_pwexp
generate lexposure = ln(_t - _t0)
poisson _d ibn.interval `X', offset(lexposure) noconstant
pex sec15_4_poisson

* 15.7-15.8 Angina: recurrent exercise times
use "$ml/angina8", clear
generate treat = regime==1 & occ>1
generate id = _n
stset second, failure(uncen) id(id)
stcox i.occ treat, vce(cluster subj)
pex sec15_8_cox_cluster
stcox treat, strata(occ) vce(cluster subj)
pex sec15_8_cox_strata
* 15.9 Shared gamma frailty
stcox i.occ treat, shared(subj)
pex sec15_9_frailty
pnum sec15_9_theta theta e(theta)
* 15.10.1 Log-normal AFT model with a shared gamma frailty
streg i.occ treat, distribution(lognormal) shared(subj) frailty(gamma)
pex sec15_10_lognormal_frailty
pnum sec15_10_lognormal_frailty_par scale e(sigma) theta e(theta) ll e(ll) chi2_theta e(chi2_c)
* 15.11 Fixed effects: subject-specific baseline hazards
stcox i.occ treat, strata(subj)
pex sec15_10_cox_strata_subj

parity_close
