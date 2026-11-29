* Principles of Econometrics (5th ed.), Chapter 15: panel data models --
* Stata reference run of chap15.do (Adkins and Hill). The LSDV regression
* lists the firm dummies first, as patsy orders C(firm).
clear all
do poe_setup.do
parity_open ch15

* Example 15.1  The NLS panel
use "$poe/nls_panel", clear
xtset id year
psum ex15_1 lwage educ south black union exper tenure

* Example 15.2  First differences: chemical firms, 2005-2006
use "$poe/chemical2", clear
keep if year > 2004
xtset firm year
reg lsales lcapital llabor
pex ex15_2_pooled
regress D.lsales D.lcapital D.llabor, noconstant
pex ex15_2_fd

* Example 15.3  First differences: wages, 1987-1988
use "$poe/nls_panel", clear
keep if year > 86
xtset id year
regress D.lwage D.educ D.exper, noconstant
pex ex15_3_a
regress D.lwage D.exper, noconstant
pex ex15_3_b

* Examples 15.4-15.5  The within (fixed effects) estimator
use "$poe/chemical2", clear
keep if year > 2004
xtset firm year
xtreg lsales lcapital llabor, fe
pex ex15_4
use "$poe/chemical2", clear
xtset firm year
xtreg lsales lcapital llabor, fe
pex ex15_5
psc ex15_5_sigma_u e(sigma_u)
psc ex15_5_sigma_e e(sigma_e)
psc ex15_5_f_f e(F_f)

* Example 15.6  The LSDV estimator
reg lsales bn.firm lcapital llabor, noconstant
pex ex15_6_lsdv

* Examples 15.7-15.8  Robust and cluster-robust standard errors
reg lsales lcapital llabor
pex ex15_7_ols
reg lsales lcapital llabor, vce(robust)
pex ex15_7_robust
reg lsales lcapital llabor, vce(cluster firm)
pex ex15_7_cluster
xtreg lsales lcapital llabor, fe vce(cluster firm)
pex ex15_8_cluster

* Example 15.9  Random effects
xtreg lsales lcapital llabor, re
pex ex15_9
psc ex15_9_theta e(theta)
psc ex15_9_sigma_u e(sigma_u)
xtreg lsales lcapital llabor, re vce(cluster firm)
pex ex15_9_cluster

* Example 15.10  Random effects for the wage equation, and by hand
use "$poe/nls_panel", clear
xtset id year
global x1list educ exper exper2 tenure tenure2 black south union
xtreg lwage $x1list, fe
pex ex15_10_fe
scalar sig2e = e(sigma_e)^2
xtreg lwage $x1list, re
pex ex15_10_re
psc ex15_10_theta e(theta)
xtreg lwage $x1list, be
pex ex15_10_be
scalar sig2u = e(rss)/e(df_r) - sig2e/e(Tbar)
scalar theta = 1-sqrt(sig2e/(e(Tbar)*sig2u+sig2e))
psc ex15_10_theta_hand theta
gen one = 1
foreach var in lwage one $x1list {
    by id: egen `var'bar = mean(`var')
    gen `var'd = `var' - theta*`var'bar
}
reg lwaged educd experd exper2d tenured tenure2d blackd southd uniond oned, noconstant
pex ex15_10_gls

* Example 15.11  Testing for random effects (chemical firms, 2004-2006)
use "$poe/chemical3", clear
xtset firm year
xtreg lsales lcapital llabor, re
xttest0
psc ex15_11_xttest0 r(lm)
reg lsales lcapital llabor
scalar sse = e(rss)
predict ehat, resid
by firm: egen sum_ehat_id = total(ehat)
gen sum_ehat_id_sq = sum_ehat_id^2
quietly xtdescribe
scalar t = r(mean)
scalar n = r(N)
qui summarize sum_ehat_id_sq, meanonly
scalar lmstat = ((r(N)*r(mean)/t/sse)-1)*sqrt(n*t/(2*(t-1)))
psc ex15_11_lm lmstat

* Example 15.12  Hausman tests
qui xtreg lsales lcapital llabor, fe
estimates store fe
scalar b2_fe = _b[lcapital]
scalar se2_fe = _se[lcapital]
qui xtreg lsales lcapital llabor, re
estimates store re
psc ex15_12_t (b2_fe - _b[lcapital])/sqrt(se2_fe^2 - _se[lcapital]^2)
hausman fe re
psc ex15_12_hausman r(chi2)
use "$poe/nls_panel", clear
xtset id year
qui xtreg lwage $x1list, fe
estimates store fe
qui xtreg lwage $x1list, re
estimates store re
hausman fe re
psc ex15_12_wage_hausman r(chi2)

* Example 15.13  The Mundlak approach
use "$poe/chemical3", clear
sort firm year, stable
xtset firm year
foreach var in lcapital llabor {
    by firm: egen `var'bar = mean(`var')
}
reg lsales lcapital llabor lcapitalbar llaborbar, vce(cluster firm)
pex ex15_13_ols
test lcapitalbar llaborbar
psc ex15_13_ols_f r(F)
xtreg lsales lcapital llabor lcapitalbar llaborbar, re
pex ex15_13_re
test lcapitalbar llaborbar
psc ex15_13_re_chi2 r(chi2)
xtreg lsales lcapital llabor lcapitalbar llaborbar, re vce(cluster firm)
pex ex15_13_re_cluster
test lcapitalbar llaborbar
psc ex15_13_re_cluster_chi2 r(chi2)
use "$poe/nls_panel", clear
xtset id year
global x1list exper exper2 tenure tenure2 south union
foreach var of global x1list {
    by id: egen `var'bar = mean(`var')
}
xtreg lwage experbar exper2bar tenurebar tenure2bar southbar unionbar $x1list educ black, re
pex ex15_13_wage
testparm *bar
psc ex15_13_wage_chi2 r(chi2)
xtreg lwage experbar exper2bar tenurebar tenure2bar southbar unionbar $x1list educ black, re vce(cluster id)
pex ex15_13_wage_cluster
testparm *bar
psc ex15_13_wage_cluster_chi2 r(chi2)

* Example 15.16  The Hausman-Taylor estimator
use "$poe/nls_panel", clear
xtset id year
xthtaylor lwage educ black exper exper2 tenure tenure2 south union, endog(south educ) constant(educ black)
pex ex15_16
psc ex15_16_sigma_u e(sigma_u)
psc ex15_16_sigma_e e(sigma_e)
parity_close
