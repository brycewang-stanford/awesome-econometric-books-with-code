* Arel-Bundock, Model to Meaning (2026), Chapter 12 -- Stata reference run.
* Mixed logit with a random intercept and a random gender slope by state. Shown for
* information: the script is compared with the book's own R fit (r/ch12.R), because
* melogit does not find the maximum on its own (see below).
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
parity_open ch12

m2muse ces_survey
gen double woman = gender == "Woman":gender
* two rows to predict: a man aged 50-59, 4-year degree, no military household, in CA and AL
local N = _N
set obs `=`N' + 2'
replace state = "CA":state in `=`N' + 1'
replace state = "AL":state in `=`N' + 2'
replace age = "50-59":age in `=`N' + 1'/l
replace education = 5 in `=`N' + 1'/l
replace military = 0 in `=`N' + 1'/l
replace woman = 0 in `=`N' + 1'/l

* Stata's melogit does not find the maximum of this likelihood on its own: from
* its default starting values it stops with r(430) "not concave" at ll -1908.58,
* and from neutral ones (logit coefficients, variances 0.01, covariance 0) it
* declares convergence at ll -1895.4284, below the maximum. The random-intercept
* and random-slope variances are tiny and almost perfectly correlated, so the
* likelihood is flat in their direction and its Hessian is near singular. Started
* at the logit coefficients and at the variance components of the book's glmmTMB
* fit (as sp.melogit reproduces them), Stata stays at ll -1895.3272, the maximum,
* but cannot declare convergence (the Hessian is not negative definite there):
* iterate(20) stops it, and the estimates it posts are those at the maximum.
logit defund i.age i.education military woman
matrix bl = e(b)
capture melogit defund i.age i.education military woman || state: woman, ///
    covariance(unstructured) intmethod(laplace) iterate(0)
matrix b0 = e(b)
forvalues j = 1/`=colsof(bl)' {
    matrix b0[1, `j'] = bl[1, `j']
}
local c1 = colnumb(b0, "/var(woman[state])")
local c2 = colnumb(b0, "/var(_cons[state])")
local c3 = colnumb(b0, "/cov(woman[state],_cons[state])")
matrix b0[1, `c1'] = 0.0013
matrix b0[1, `c2'] = 0.0043
matrix b0[1, `c3'] = 0.0023
melogit defund i.age i.education military woman || state: woman, covariance(unstructured) ///
    intmethod(laplace) from(b0) iterate(20)
display "log likelihood " %12.4f e(ll) ", converged " e(converged)
pex sec12_2_melogit
predict double mu, mu conditional(ebmodes)
pnum sec12_2_pred CA mu[`=`N' + 1'] AL mu[`=`N' + 2']
margins in `=`N' + 1'/l, predict(mu fixedonly) noesample post
prow sec12_2_pred_fixed r1 _b[_cons] _se[_cons]
prow sec12_2_pred_fixed r2 _b[_cons] _se[_cons]

parity_close
