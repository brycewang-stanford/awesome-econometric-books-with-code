* Microeconometrics Using Stata (2nd ed.), Chapter 9: linear panel-data
* models, extensions -- Stata reference run of mus209panlinext.do.
* Needs xtscc and xtabond2 (both on SSC).
clear all
do mus_setup.do
parity_open ch09

* 9.2-9.4  Panel IV, Hausman-Taylor and dynamic panels: the PSID wage panel
use "$mus/mus208psid", clear
xtset id t
xtivreg lwage exp exp2 (wks = ms), fe vce(robust)
pex sec9_2_xtivreg
xthtaylor lwage occ south smsa ind exp exp2 wks ms union fem blk ed, ///
    endog(exp exp2 wks ms union ed) vce(robust)
pex sec9_3_ht

xtabond lwage, lags(2) vce(robust)
pex sec9_4_ab1
xtabond lwage, lags(2) twostep vce(robust)
pex sec9_4_ab2
xtabond lwage, lags(2) vce(robust) maxldep(1)
pex sec9_4_ab_max1
xtabond lwage occ south smsa ind, lags(2) maxldep(3) pre(wks,lag(1,2)) ///
    endogenous(ms,lag(0,2)) endogenous(union,lag(0,2)) twostep vce(robust) artests(3)
pex sec9_4_ab_full
estat abond
psc sec9_4_ar1 r(arm)[1,2]
psc sec9_4_ar2 r(arm)[2,2]
qui xtabond lwage occ south smsa ind, lags(2) maxldep(3) pre(wks,lag(1,2)) ///
    endogenous(ms,lag(0,2)) endogenous(union,lag(0,2)) twostep artests(3)
estat sargan
psc sec9_4_sargan e(sargan)
xtdpdsys lwage occ south smsa ind, lags(2) maxldep(3) pre(wks,lag(1,2)) ///
    endogenous(ms,lag(0,2)) endogenous(union,lag(0,2)) twostep vce(robust) artests(3)
pex sec9_4_sys

* xtabond2: AR(2) in levels as instruments for an AR(2) model
xtabond2 lwage L.lwage L2.lwage, gmmstyle(L2.lwage) h(1) small twostep robust
pex sec9_4_ab2_x
* 9.5  Long panels: cigarette demand in 10 states over 30 years
use "$mus/mus209cigar", clear
qui xtset state year
psum sec9_5_summ lnc lnp lny lnpmin
xtgls lnc lnp lny lnpmin year, panels(correlated) corr(psar1)
pex sec9_5_gls_cpsar
qui xtpcse lnc lnp lny lnpmin year, corr(ind) independent nmk
pex sec9_5_ols_iid
xtscc lnc lnp lny lnpmin year, lag(4)
pex sec9_5_ols_dk
qui xtpcse lnc lnp lny lnpmin year, corr(ind)
pex sec9_5_pcse_cor
qui xtpcse lnc lnp lny lnpmin year, corr(ar1)
pex sec9_5_pcse_ar1
qui xtgls lnc lnp lny lnpmin year, corr(ar1) panels(iid)
pex sec9_5_fgls_ar1
qui xtgls lnc lnp lny lnpmin year, corr(ar1) panels(correlated)
pex sec9_5_fgls_car

* 9.6  Fixed and random effects in a long panel
qui xtscc lnc lnp lny lnpmin, lag(4)
pex sec9_6_ols_dk
qui xtreg lnc lnp lny lnpmin, fe
pex sec9_6_fe
qui xtreg lnc lnp lny lnpmin, re
pex sec9_6_re
qui xtregar lnc lnp lny lnpmin, fe
pex sec9_6_fe_regar
qui xtregar lnc lnp lny lnpmin, re
pex sec9_6_re_regar
qui xtscc lnc lnp lny lnpmin, fe lag(4)
pex sec9_6_fe_dk

* 9.7  Separate regressions by state
forvalues s = 1/10 {
    qui regress lnc lnp lny lnpmin year if state == `s'
    pex sec9_7_state`s'
}

parity_close
