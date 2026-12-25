* Huber, Causal Analysis (2023), Chapter 4 -- Stata reference run.
* The author's Stata code for R examples 7-21 (original/causal_analysis_stata_code.do)
* plus the export lines, with these changes so that Stata computes what the
* book's R code computes:
*   - the bootstraps (examples 11, 12, 18, 19) loop over the NumPy resamples
*     that ch04_selection_on_observables.py writes to $hca/boot;
*   - example 12 trims the propensity score at 0.05 as causalweight::treatweight
*     does (the author's teffects ipw does not trim);
*   - example 13 runs the weighted regression with HC3 standard errors (R's
*     vcovHC), example 17 matches on the score with all ties kept (Matching::Match,
*     teffects nnmatch) rather than with psmatch2;
*   - the probit of the bootstrap resamples keeps a covariate that predicts
*     treatment perfectly (option asis), as R's glm does: by default Stata drops
*     it and the units it predicts;
*   - the propensity scores are stored as doubles (predict double): rounded to
*     floats, they change the nearest neighbours in 69 of the 999 resamples of
*     example 11.
* Packages: psweight, psmatch2 (pstest), ivqte (SSC); drglm (SJ st0290).
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
if "$hca" == "" global hca "~/.cache/hca-data"
capture which drglm
if _rc net install st0290, from(http://www.stata-journal.com/software/sj13-1)
parity_open ch04

local X age educ nodegr married black hisp re74 re75 u74 u75

* 7  OLS with treatment-covariate interactions (lalonde)
import delimited "$hca/csv/lalonde.csv", clear asdouble
gen D = treat
gen Y = re78
local DXdemeaned
foreach v of local X {
    quietly summarize `v'
    gen D_dm_`v' = D * (`v' - r(mean))
    local DXdemeaned `DXdemeaned' D_dm_`v'
}
reg Y D `X' `DXdemeaned', vce(hc3)
pex ex4_7

* 8  pair matching on the covariates (ATET, inverse-variance metric)
teffects nnmatch (Y `X') (D), atet nneighbor(1) metric(ivariance) vce(iid)
pest ex4_8 el(e(b),1,1) sqrt(el(e(V),1,1)) e(N)

* 9  1:3 matching with bias adjustment
teffects nnmatch (Y `X') (D), atet nneighbor(3) metric(ivariance) biasadj(`X') vce(iid)
pest ex4_9 el(e(b),1,1) sqrt(el(e(V),1,1)) e(N)

* 10 propensity score matching with bias adjustment
logit D `X'
predict double ps, pr
teffects nnmatch (Y ps) (D), atet biasadj(ps) metric(ivariance) vce(iid)
pest ex4_10 el(e(b),1,1) sqrt(el(e(V),1,1)) e(N)
local att10 = el(e(b),1,1)
drop ps

* 11 bootstrap of example 10, 999 resamples (shared draws)
gen long obs = _n
merge 1:1 obs using "$hca/boot/lalonde_999.dta", nogenerate assert(match)
tempname bb
tempfile bres
postfile `bb' double b using `bres'
forvalues r = 1/999 {
    preserve
    quietly keep if w`r' > 0
    quietly expand w`r'
    quietly logit D `X'
    quietly predict double ps, pr
    quietly teffects nnmatch (Y ps) (D), atet biasadj(ps) metric(ivariance) vce(iid)
    post `bb' (el(e(b),1,1))
    restore
}
postclose `bb'
preserve
use `bres', clear
summarize b
local se11 = r(sd)
restore
pest ex4_11 `att10' `se11' _N
psc ex4_11_p 2*normal(-abs(`att10'/`se11'))

* lbw: smoking and birth weight
local XL white age lwt ptl ht ui ftv
capture program drop ipwtrim
program define ipwtrim, rclass
    * causalweight::treatweight: probit score, units outside [trim, 1-trim]
    * dropped, normalized inverse probability weights
    syntax varname, trim(real) x(varlist)
    tempvar ps
    quietly probit D `x', asis
    quietly predict double `ps', pr
    quietly summarize `varlist' [aw = D/`ps'] if inrange(`ps', `trim', 1-`trim'), meanonly
    local mu1 = r(mean)
    quietly summarize `varlist' [aw = (1-D)/(1-`ps')] if inrange(`ps', `trim', 1-`trim'), meanonly
    return scalar effect = `mu1' - r(mean)
    quietly count if !inrange(`ps', `trim', 1-`trim')
    return scalar ntrimmed = r(N)
end
capture program drop ipwboot
program define ipwboot, rclass
    * the same estimator on the 999 shared resamples; returns the bootstrap SE
    syntax varname, trim(real) x(varlist)
    tempname bb
    tempfile bres
    postfile `bb' double b using `bres'
    forvalues r = 1/999 {
        preserve
        quietly keep if w`r' > 0
        quietly expand w`r'
        ipwtrim `varlist', trim(`trim') x(`x')
        post `bb' (r(effect))
        restore
    }
    postclose `bb'
    preserve
    use `bres', clear
    quietly summarize b
    return scalar se = r(sd)
    restore
end

import delimited "$hca/csv/lbw.csv", clear asdouble
gen D = smoke
gen Y = bwt
gen white = race == 1
gen long obs = _n
merge 1:1 obs using "$hca/boot/lbw_999.dta", nogenerate assert(match)

* 12 IPW (probit score, trimming at 0.05), bootstrap standard error
ipwtrim Y, trim(0.05) x(`XL')
local b12 = r(effect)
ipwboot Y, trim(0.05) x(`XL')
pest ex4_12 `b12' r(se)

* 13 covariate balancing propensity score (over-identified, ATE), weighted OLS
psweight cbpsoid D `XL', ate
regress Y D [aw=_weight], vce(hc3)
pex ex4_13
capture drop _weight* _pscore _treated
*    the just-identified CBPS (exact balance), for comparison
psweight cbps D `XL', ate
regress Y D [aw=_weight], vce(hc3)
pex ex4_13_exact
capture drop _weight* _pscore _treated

* 14 doubly robust estimation (drgee / drglm)
drglm Y D, outcome(`XL') exposure(`XL') elink(logit)
psc ex4_14 _b[D]

* 15 the propensity score (logit) among treated and non-treated
logit D `XL'
predict double ps, pr
summarize ps if D == 1, detail
pnum ex4_15_d1 min r(min) p50 r(p50) mean r(mean) max r(max)
summarize ps if D == 0, detail
pnum ex4_15_d0 min r(min) p50 r(p50) mean r(mean) max r(max)

* 16 pair matching on the score without replacement (MatchIt; psmatch2), balance
psmatch2 D `XL', outcome(Y) logit noreplacement descending
pest ex4_16 r(att) r(seatt)
pstest `XL', both
pnum ex4_16_bal r2 r(r2aft) meanbias r(meanbiasaft) medbias r(medbiasaft) B r(Baft) R r(Raft)
drop _*

* 17 pair matching on the score (all ties kept), without and with common support
teffects nnmatch (Y ps) (D), atet vce(iid)
pest ex4_17 el(e(b),1,1) sqrt(el(e(V),1,1)) e(N)
summarize ps if D == 1
local lo1 = r(min)
local hi1 = r(max)
summarize ps if D == 0
local lo = max(`lo1', r(min))
local hi = min(`hi1', r(max))
teffects nnmatch (Y ps) (D) if inrange(ps, `lo', `hi'), atet vce(iid)
pest ex4_17_cs el(e(b),1,1) sqrt(el(e(V),1,1)) e(N)

* 18 balance check: IPW "effect" on a covariate (ptl), trimming at 0.05
ipwtrim ptl, trim(0.05) x(`XL')
local b18 = r(effect)
ipwboot ptl, trim(0.05) x(`XL')
pest ex4_18 `b18' r(se)

* 19 the same with trimming at 0.1
ipwtrim ptl, trim(0.1) x(`XL')
local b19 = r(effect)
psc ex4_19_ntrimmed r(ntrimmed)
ipwboot ptl, trim(0.1) x(`XL')
pest ex4_19 `b19' r(se)

* 21 quantile treatment effects (Firpo 2007), games with metascore > 75 as treatment
import delimited "$hca/csv/games.csv", clear asdouble
egen miss = rowmiss(_all)
drop if miss > 0
drop miss
gen D = (metascore > 75)
gen Y = sales
gen action = (genre == "Action")
* the author writes `ivqte Y year i.action userscore (D)`, which asks for
* conditional QTEs (and stops: one quantile only); the covariates of the
* unconditional (Firpo) estimator go into continuous() and dummy()
ivqte Y (D), continuous(year userscore) dummy(action) quantiles(0.05 0.10 0.15 0.20 0.25 0.30 0.35 0.40 0.45 0.50 0.55 0.60 0.65 0.70 0.75 0.80 0.85 0.90 0.95)
matrix B = e(b)
local cmd ""
forvalues i = 1/19 {
    local cmd `cmd' q`=5*`i'' B[1,`i']
}
pnum ex4_21 `cmd'

parity_close
