* Cunningham, Causal Inference: The Mixtape (2021), Chapter 7 -- Stata reference run.
* The book's code (card.do, judge_fe.do / bail.do) plus the export lines.
* Packages: jive (Stata Journal st0108: net install st0108, from(http://www.stata-journal.com/software/sj6-3)).
version 18
clear
set more off
adopath + "../../../tools/stata"
if "$mixtape" == "" global mixtape "https://github.com/scunning1975/mixtape/raw/master"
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
    p = ((n + 1)..(k - 1), 1..n, k)
    st_matrix(bn, b[p]); st_matrixcolstripe(bn, cs[p', .]); st_matrixrowstripe(bn, rs)
    st_matrix(vn, V[p, p]); st_matrixcolstripe(vn, cs[p', .]); st_matrixrowstripe(vn, cs[p', .])
}
end

parity_open ch07

* 7.1 Card (1995): college in the county as an instrument for schooling (card.do)
use "$mixtape/card.dta", clear
reg lwage educ exper black south married smsa
pex ex7_1_ols
ivregress 2sls lwage (educ=nearc4) exper black south married smsa, first
endog_last 1
pex ex7_1_2sls
reg educ nearc4 exper black south married smsa
pex ex7_1_first
test nearc4
psc ex7_1_first_f r(F)

* 7.2 Judge fixed effects: pretrial detention and guilty pleas (judge_fe.do, bail.do)
use "$mixtape/judge_fe.dta", clear
global judge_pre judge_pre_1 judge_pre_2 judge_pre_3 judge_pre_4 judge_pre_5 judge_pre_6 judge_pre_7 judge_pre_8
global demo      black age male white
global off       fel mis sum F1 F2 F3 F M1 M2 M3 M
global prior     priorCases priorWI5 prior_felChar prior_guilt onePrior threePriors
global control2  day day2 day3 bailDate t1 t2 t3 t4 t5 t6

* Naive OLS
reg guilt jail3 $control2, robust
pex ex7_2_ols_min
reg guilt jail3 possess robbery DUI1st drugSell aggAss $demo $prior $off $control2, robust
pex ex7_2_ols_max

* First stage (bail.do)
reg jail3 $judge_pre $control2, robust
pex ex7_2_first_min
test $judge_pre
psc ex7_2_first_min_f r(F)

* 2SLS
ivregress 2sls guilt (jail3= $judge_pre) $control2, robust
endog_last 1
pex ex7_2_2sls_min
ivregress 2sls guilt (jail3= $judge_pre) possess robbery DUI1st drugSell aggAss $demo $prior $off $control2, robust
endog_last 1
pex ex7_2_2sls_max

* JIVE
jive guilt (jail3= $judge_pre) $control2, robust
endog_last 1
pex ex7_2_jive_min
jive guilt (jail3= $judge_pre) possess robbery DUI1st drugSell aggAss $demo $prior $off $control2, robust
endog_last 1
pex ex7_2_jive_max

parity_close
