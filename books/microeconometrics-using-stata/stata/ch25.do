* Microeconometrics Using Stata (2nd ed.), Chapter 25: endogenous treatment,
* synthetic control, regression discontinuity -- Stata reference run of
* mus225treatext.do. eregress, synth, ivqte aai, cdeco and graphs are left
* out; the random draws come from mus_data.py.
clear all
do mus_setup.do
parity_open ch25

* 25.3  Endogenous binary treatment: drug expenditure
use "$mus/mus207mepspresdrugs", clear
global x2list totchr age female blhisp linc
etregress ldrugexp $x2list, treat(hi_empunion = $x2list ssiratio) vce(robust) nolog
pex sec25_3_etreg, eq(ldrugexp)
psc sec25_3_etreg_rho e(rho)
margins, predict(cte)
pmg sec25_3_cte

* 25.4  Treatment effects in a Poisson model: a 2,000-row subsample
import delimited using "$mus/ch25_sample.csv", clear
tempfile keep
save `keep'
use "$mus/mus210mepsdocvisyoung", clear
generate long row = _n
merge 1:1 row using `keep', keep(match) nogenerate
keep if docvis < 50
psum sec25_4_summ docvis private chronic female age income
regress docvis private, vce(robust)
pex sec25_4_ols
qui poisson docvis i.private i.chronic i.female age, vce(robust)
margins, dydx(i.private)
pmg sec25_4_poisson_me
etpoisson docvis i.chronic i.female age, treat(private = i.chronic i.female age income) vce(robust) nolog
pnz sec25_4_etpois

* 25.5  The Oregon experiment: intention to treat, OLS, first stage and IV
use "$mus/mus224ohiesmallrecode", clear
global xlist dhhsize2 dhhsize3 dlotdraw* dsurvdraw*
foreach tag in x none {
    if "`tag'" == "none" global xlist
    qui regress oop lottery $xlist, vce(cluster household_id)
    pkeep sec25_5_intent_`tag' lottery
    qui regress oop medicaid $xlist, vce(cluster household_id)
    pkeep sec25_5_ols_`tag' medicaid
    qui regress medicaid lottery $xlist, vce(cluster household_id)
    pkeep sec25_5_first_`tag' lottery
    qui ivregress 2sls oop (medicaid = lottery) $xlist, vce(cluster household_id)
    pkeep sec25_5_iv_`tag' medicaid
}

* 25.6  Sharp RD with simulated data
import delimited using "$mus/sim_ch25_rd.csv", clear asdouble
generate double x = 0.25*(_n - 250) + 5*v
generate double xsq = x^2
generate double D = x > 0
generate double y = -10 + 80*D + 2*x - 0.025*xsq + 60*e
psum sec25_6_summ y x D
generate double Dx = D*x
generate double Dxsq = D*xsq
regress y D x xsq Dx Dxsq, vce(robust)
pex sec25_6_global
qui lpoly y x if D == 0, kernel(triangle) bwidth(20) degree(1) at(x) generate(yminus) nograph
qui lpoly y x if D == 1, kernel(triangle) bwidth(20) degree(1) at(x) generate(yplus) nograph
qui summarize x if D == 1
generate double tmp = yplus if x == r(min)
qui summarize tmp
scalar a = r(mean)
qui summarize x if D == 0
generate double tmp2 = yminus if x == r(max)
qui summarize tmp2
psc sec25_6_ll_ate a - r(mean)

* 25.7  Senate elections (Cattaneo, Frandsen and Titiunik)
use "$mus/mus225rdsenate", clear
psum sec25_7_summ vote margin
generate d = margin > 0
qui regress vote i.d##c.margin##c.margin##c.margin##c.margin, vce(robust)
pkeep sec25_7_quartic 1.d
qui regress vote i.d##c.margin##c.margin##c.margin##c.margin, vce(cluster state)
pkeep sec25_7_quartic_cl 1.d
rdrobust vote margin, c(0) all
prd sec25_7_default
rdrobust vote margin, c(0) all h(10 10) rho(0.5) p(1) kernel(triangular)
prd sec25_7_p1tri
rdrobust vote margin, c(0) all h(10 10) rho(0.5) p(1) kernel(tri) vce(hc0)
prd sec25_7_p1hc0
rdrobust vote margin, c(0) all h(10 10) rho(0.5) p(1) kernel(uniform)
prd sec25_7_p1unif
rdrobust vote margin, c(0) all h(10 10) rho(0.5) p(2) kernel(triangular)
prd sec25_7_p2tri
rdrobust vote margin, c(0) all h(15 15) rho(0.5) p(2) kernel(triangular)
prd sec25_7_wide
rdrobust vote margin, c(0) all h(5 5) rho(0.5) p(2) kernel(triangular)
prd sec25_7_narrow
rdbwselect vote margin, c(0) all
prbw sec25_7_bw mserd msetwo msesum cerrd certwo cersum
qui merge 1:1 _n using "$mus/mus225rdsenate", nogenerate
preserve
import delimited using "$mus/sim_ch25_fuzzy.csv", clear asdouble
tempfile u
save `u'
restore
merge 1:1 _n using `u', nogenerate
gen dtreat = margin > 0
replace dtreat = 1 if (u1 < 0.1 & margin < 0)
replace dtreat = 0 if (u2 < 0.4 & margin > 0)
rdrobust vote margin, c(0) fuzzy(dtreat) all
prd sec25_7_fuzzy

* 25.12  Unconditional quantile treatment effects (Firpo), SSC ivqte
use "$mus/mus203mepsmedexp", clear
drop if ltotexp == .
ivqte ltotexp (suppins), dummy(white female) continuous(totchr age) ///
   quantile(0.25(0.25)0.75) variance trim(0.1)
pex sec25_12_uqte

parity_close
