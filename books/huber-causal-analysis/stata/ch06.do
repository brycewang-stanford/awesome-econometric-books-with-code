* Huber, Causal Analysis (2023), Chapter 6 -- Stata reference run.
* The author's Stata code for R examples 33-37 (original/causal_analysis_stata_code.do)
* plus the export lines, with these changes so that Stata computes what the
* book's R code computes:
*   - example 34: R's summary(ivreg, vcov = vcovHC) is HC3, which ivregress
*     does not offer; it is computed in Mata after ivregress (the author's
*     vce(robust), HC0, is exported as well);
*   - example 35: causalweight::lateweight (probit score of the instrument,
*     trimming at 0.05, normalized weights) by hand, the bootstrap over the
*     NumPy resamples ch06_instrumental_variables.py writes to $hca/boot (the
*     author's lateffects kappa needs Stata 19 and is another estimator).
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
if "$hca" == "" global hca "~/.cache/hca-data"
parity_open ch06

* 33 ITT, first stage and LATE (JC)
import delimited "$hca/csv/JC.csv", clear asdouble
gen Z = assignment
gen D = trainy1
gen Y = earny4
summarize Y if Z == 1, meanonly
scalar meanY1 = r(mean)
summarize Y if Z == 0, meanonly
scalar meanY0 = r(mean)
scalar ITT = meanY1 - meanY0
summarize D if Z == 1, meanonly
scalar meanD1 = r(mean)
summarize D if Z == 0, meanonly
scalar meanD0 = r(mean)
scalar first = meanD1 - meanD0
pnum ex6_33 itt ITT first first late ITT/first

* 34 two-stage least squares, heteroskedasticity-robust standard errors
ivregress 2sls Y (D = Z), vce(robust)
pex ex6_34_hc0
* HC3 of sandwich::vcovHC(ivreg): projected regressors, leverage from them
quietly regress D Z
predict double Dhat, xb
gen double one = 1
ivregress 2sls Y (D = Z)
predict double e, residuals
mata:
    X = st_data(., ("Dhat", "one"))
    e = st_data(., "e")
    XXi = invsym(X' * X)
    h = rowsum((X * XXi) :* X)
    V = XXi * (X' * (X :* ((e :/ (1 :- h)) :^ 2))) * XXi
    st_matrix("V3", V)
end
matrix colnames V3 = D _cons
matrix rownames V3 = D _cons
capture program drop repostV
program define repostV, eclass
    ereturn repost V = V3
end
repostV
pex ex6_34
drop e Dhat one

* 35 IPW estimation of the LATE with covariates (c401k), bootstrap with 299 resamples
capture program drop lateweight
program define lateweight, rclass
    syntax , x(varlist) [trim(real 0.05)]
    tempvar ps
    quietly probit Z `x'
    quietly predict double `ps', pr
    foreach v in Y D {
        quietly summarize `v' [aw = Z/`ps'] if inrange(`ps', `trim', 1-`trim'), meanonly
        local m1 = r(mean)
        quietly summarize `v' [aw = (1-Z)/(1-`ps')] if inrange(`ps', `trim', 1-`trim'), meanonly
        local d`v' = `m1' - r(mean)
    }
    return scalar itt = `dY'
    return scalar first = `dD'
    return scalar late = `dY'/`dD'
end
import delimited "$hca/csv/c401k.csv", clear asdouble
gen D = p401k
gen Z = e401k
gen Y = nettfa
local X inc incsq marr male age agesq fsize
lateweight, x(`X')
local late = r(late)
local first = r(first)
gen long obs = _n
merge 1:1 obs using "$hca/boot/c401k_299.dta", nogenerate assert(match)
tempname bb
tempfile bres
postfile `bb' double(late first) using `bres'
forvalues r = 1/299 {
    preserve
    quietly keep if w`r' > 0
    quietly expand w`r'
    lateweight, x(`X')
    post `bb' (r(late)) (r(first))
    restore
}
postclose `bb'
preserve
use `bres', clear
summarize late
local se_late = r(sd)
summarize first
local se_first = r(sd)
restore
pest ex6_35 `late' `se_late'
pest ex6_35_first `first' `se_first'

parity_close
