* Thompson, Bayesian Analysis with Stata, Chapter 5 (ch05.do).
* The artificial chains are NumPy draws written by python bas_data.py.
clear all
do bas_setup.do
parity_open ch05

import delimited using "$csv/ch05_short.csv", clear asdouble
forvalues k = 1/4 {
    pchain sec5_2_c`k' c`k'
}

import delimited using "$csv/ch05_long.csv", clear asdouble
pchain sec5_3_long theta
gen t = _n
tsset t
corrgram theta, lags(10)
matrix A = r(AC)
local cmd ""
forvalues j = 1/10 {
    local cmd "`cmd' ac`j' A[1,`j']"
}
pnum sec5_3_ac `cmd'

import delimited using "$csv/ch05_three.csv", clear asdouble
forvalues k = 1/3 {
    pchain sec5_4_c`k' theta`k'
}
* coda::gelman.diag (point estimate and upper limit, Brooks-Gelman df correction)
mata:
void gelman(real matrix X, real scalar conf)
{
    real scalar n, m, W, B, s2v, xbarv, V, varW, varB, covWB, covWB2, varV, dfV, Rfix, Rrand
    real rowvector s2, xbar
    n = rows(X); m = cols(X)
    xbar = mean(X)
    s2 = diagonal(variance(X))'
    W = mean(s2')
    B = n * variance(xbar')
    varW = variance(s2') / m
    varB = B^2 * 2 / (m - 1)
    covWB = (n / m) * (correlation((s2', (xbar:^2)'))[1,2] * sqrt(variance(s2') * variance((xbar:^2)')) ///
             - 2 * mean(xbar') * correlation((s2', xbar'))[1,2] * sqrt(variance(s2') * variance(xbar')))
    V = (n - 1) * W / n + (1 + 1 / m) * B / n
    varV = ((n - 1)^2 * varW + (1 + 1 / m)^2 * varB + 2 * (n - 1) * (1 + 1 / m) * covWB) / n^2
    dfV = 2 * V^2 / varV
    Rfix = (n - 1) / n
    Rrand = (1 + 1 / m) * (1 / n) * (B / W)
    st_numscalar("psrf", sqrt((dfV + 3) / (dfV + 1) * (Rfix + Rrand)))
    st_numscalar("upper", sqrt((dfV + 3) / (dfV + 1) * (Rfix + invF(m - 1, 2 * W^2 / varW, (1 + conf) / 2) * Rrand)))
}
end
mata: gelman(st_data(., "theta1 theta2 theta3"), 0.95)
pnum sec5_4_bgr psrf psrf upper upper
mata: gelman(st_data(501::1000, "theta1 theta2 theta3"), 0.95)
pnum sec5_4_bgr_late psrf psrf upper upper

* 5.6 the stored chain
use "$bas/betablocker_mcmc.dta", clear
foreach s in mean sd q025 q50 q975 {
    local c_`s' ""
}
foreach v of varlist _all {
    quietly summarize `v'
    local c_mean "`c_mean' `v' `=string(r(mean), "%21.0g")'"
    local c_sd "`c_sd' `v' `=string(r(sd), "%21.0g")'"
    mata: x = sort(st_data(., "`v'"), 1); n = rows(x)
    foreach p in 025 50 975 {
        mata: h = (n - 1) * `p'/(`p' == 50 ? 100 : 1000) + 1; lo = floor(h); st_local("q", strofreal(x[lo] + (h - lo) * (x[lo + 1] - x[lo]), "%21.0g"))
        local c_q`p' "`c_q`p'' `v' `q'"
    }
}
foreach s in mean sd q025 q50 q975 {
    pnum sec5_6_`s' `c_`s''
}

* Section 5.6: the book's beta-blocker posterior, sampled by bayesmh on the
* 44 trial arms (llf: binomial log likelihood, risk p_i in the control arm
* and phi*p_i in the treated arm), one Metropolis block per parameter
use "$bas/betablocker.dta", clear
gen study = _n
reshape long y n, i(study) j(t)
bayesmh y, likelihood(llf(y*log({p:ibn.study, noconstant}*cond(t == 1, {phi}, 1)) ///
    + (n-y)*log(1 - {p:}*cond(t == 1, {phi}, 1)))) ///
    prior({p:}, beta(4, 36)) prior({phi}, gamma(2, 0.5)) block({p:}, split) block({phi}) ///
    initial({p:} 0.1 {phi} 1) rseed(386719) mcmcsize(50000) burnin(5000)
pmcmc sec5_6_bayes

parity_close
