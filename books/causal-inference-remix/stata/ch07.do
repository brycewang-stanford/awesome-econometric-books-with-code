* Cunningham, Causal Inference: The Remix (2026), Chapter 7 -- Stata reference run.
* The book's wald_2sls.do, weakiv.do, judge_fe.do and fish.do plus the export lines.
* Packages: weakivtest, twostepweakiv, ivreg2, moremata (ssc); jive (Stata Journal st0108).
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
if "$remix" == "" global remix "~/.cache/remix-data"
foreach p in ivreg2 weakivtest twostepweakiv moremata {
    capture which `p'
    if _rc ssc install `p', replace
}
capture which jive
if _rc net install st0108, from(http://www.stata-journal.com/software/sj6-3) replace

* ivregress (and jive) put the endogenous regressor first in e(b); StatsPAI
* lists it after the exogenous ones. -endog_last- reposts e(b) and e(V) with the
* first n columns moved just before _cons, so pex lines the terms up.
capture program drop endog_last
program define endog_last
    args n
    tempname b V
    local N = e(N)
    matrix `b' = e(b)
    matrix `V' = e(V)
    mata: _endog_last("`b'", "`V'", `n')
    ereturn post `b' `V', obs(`N')
end
capture mata mata drop _endog_last()
mata:
void _endog_last(string scalar bn, string scalar vn, real scalar n)
{
    real matrix b, V
    string matrix cs, rs
    real rowvector p
    real scalar k
    b = st_matrix(bn); V = st_matrix(vn)
    cs = st_matrixcolstripe(bn); rs = st_matrixrowstripe(bn)
    k = cols(b)
    p = (k - 1 > n ? ((n + 1)..(k - 1), 1..n, k) : (1..n, k))
    st_matrix(bn, b[p]); st_matrixcolstripe(bn, cs[p', .]); st_matrixrowstripe(bn, rs)
    st_matrix(vn, V[p, p]); st_matrixcolstripe(vn, cs[p', .]); st_matrixrowstripe(vn, cs[p', .])
}
end

* The end points of twostepweakiv's AR set, e.g. "[ .144085, .247562]"
capture program drop ar_ends
program define ar_ends
    args id
    local s = subinstr(subinstr(subinstr("`e(ar_cset)'", "[", "", .), "]", "", .), " ", "", .)
    gettoken lo hi : s, parse(",")
    local hi = subinstr("`hi'", ",", "", .)
    di "AR set `e(ar_cset)'  grid: `e(grid_descript)'"
    psc `id'_lo `lo'
    psc `id'_hi `hi'
end

parity_open ch07

* 7.3 Two-stage least squares (wald_2sls.do)
use "$remix/card.dta", clear
egen mean_wage = mean(lwage)
egen mean_iv = mean(nearc4)
egen mean_educ = mean(educ)
gen yz_product = mean_wage*mean_iv
gen sz_product = mean_educ*mean_iv
gen yz = lwage*nearc4
gen sz = educ*nearc4
egen mean_yz = mean(yz)
egen mean_sz = mean(sz)
gen cov_yz = mean_yz - yz_product
gen cov_sz = mean_sz - sz_product
gen wald_iv1 = cov_yz/cov_sz
regress lwage nearc4, robust
pex sec7_3_rf
gen rf = _b[nearc4]
regress educ nearc4, robust
pex sec7_3_fs
gen fs = _b[nearc4]
gen wald_iv2 = rf/fs
regress educ  nearc4, robust
predict double shat
regress lwage  shat, robust
pex sec7_3_second
gen wald_2sls1 = _b[shat]
ivregress 2sls lwage (educ=nearc4), first robust
* (no exogenous regressors: e(b) is already educ, _cons)
pex sec7_3_2sls
gen wald_2sls2 = _b[educ]
su wald*
pnum sec7_3_wald wald_iv1 wald_iv1[1] wald_iv2 wald_iv2[1] wald_2sls1 wald_2sls1[1] wald_2sls2 wald_2sls2[1]

* 7.6 College in the county (weakiv.do)
ivregress 2sls lwage (educ=nearc4), first robust
weakivtest
pnum sec7_6_weakiv F_eff r(F_eff) c_10 r(c_TSLS_10)
twostepweakiv 2sls lwage (educ = nearc4), robust
ar_ends sec7_6_ar

* 7.7 Judge fixed effects (judge_fe.do)
use "$remix/judge_fe.dta", clear
global judge_pre judge_pre_1 judge_pre_2 judge_pre_3 judge_pre_4 judge_pre_5 judge_pre_6 judge_pre_7 judge_pre_8
global demo black age male white
global off      fel mis sum F1 F2 F3 F M1 M2 M3 M
global prior priorCases priorWI5 prior_felChar  prior_guilt onePrior threePriors
global control2     day day2 day3  bailDate t1 t2 t3 t4 t5 t6
reg guilt jail3 $control2, robust
pex sec7_7_ols_min
reg guilt jail3 possess robbery DUI1st drugSell aggAss $demo $prior $off  $control2 , robust
pex sec7_7_ols_max
ivregress 2sls guilt (jail3= $judge_pre) $control2, robust
endog_last 1
pex sec7_7_2sls_min
ivregress 2sls guilt (jail3= $judge_pre) possess robbery DUI1st drugSell aggAss $demo $prior $off $control2 , robust
endog_last 1
pex sec7_7_2sls_max
jive guilt (jail3= $judge_pre) $control2, robust
endog_last 1
pex sec7_7_jive_min
jive guilt (jail3= $judge_pre) possess robbery DUI1st drugSell aggAss $demo $prior $off $control2 , robust
endog_last 1
pex sec7_7_jive_max

* 7.7 Elasticity of demand (fish.do)
use "$remix/Fulton.dta", clear
reg q p i.Mon i.Tue i.Wed i.Thu, robust
pex sec7_7_fish_ols
ivregress 2sls q i.Mon i.Tue i.Wed i.Thu (p = Stormy), robust first
endog_last 1
pex sec7_7_fish_2sls
quietly ivregress 2sls q i.Mon i.Tue i.Wed i.Thu (p = Stormy), robust
weakivtest
pnum sec7_7_fish_weakiv F_eff r(F_eff) c_10 r(c_TSLS_10)
twostepweakiv 2sls q (p = Stormy ) i.Mon i.Tue i.Wed i.Thu, robust
ar_ends sec7_7_fish_ar

parity_close
