* Taddy, Business Data Science (2019), Chapter 3 -- Stata reference run.
* semiconductor.R (logit, FDR, out-of-sample experiment, forward stepwise,
* lasso) and browsers.R (lasso). Run ch03_regularization.py first: it writes
* the folds, the designs and the penalty paths to $bds/csv.
* Packages: lassopack (lassologit), for the logistic lasso path.
version 18
clear all
set more off
set maxvar 5000
adopath + "../../../tools/stata"
adopath + "."
if "$bds" == "" global bds "~/.cache/bds-data"
parity_open ch03

* 3.1 full logit, FDR cut, cut logit
import delimited using "$bds/semiconductor.csv", clear asdouble case(preserve)
gen long row = _n
logit FAIL SIG1-SIG200
pex sec3_1_full
local r2full = e(r2_p)
matrix T = r(table)
local names : colnames T
preserve
clear
quietly set obs 200
gen str8 v = ""
gen double p = .
forvalues j = 1/200 {
    quietly replace v = "`: word `j' of `names''" in `j'
    quietly replace p = T[4, `j'] in `j'
}
bh p, q(`=0.1*200/201')
scalar cut = r(cut)
pnum sec3_1_fdr discoveries r(k) cutoff r(cut)
quietly levelsof v if p <= scalar(cut), local(signif) clean
restore
local signif : list sort signif
* keep the signals in the order of the data
local ordered
foreach v of varlist SIG1-SIG200 {
    if `: list v in signif' local ordered `ordered' `v'
}
logit FAIL `ordered'
pex sec3_1_cut
pnum sec3_1_r2 full `r2full' cut e(r2_p)

* 3.2 out-of-sample experiment on the folds drawn by the Python script
preserve
import delimited using "$bds/csv/sc_folds.csv", clear
gen long row = _n
tempfile f
save `f'
restore
merge 1:1 row using `f', nogenerate
local args
foreach m in full cut {
    forvalues k = 1/10 {
        if "`m'" == "full" local xs SIG1-SIG200
        else local xs `ordered'
        * no finite MLE (complete separation): not compared
        capture quietly logit FAIL `xs' if fold != `k'
        if _rc == 430 {
            di "`m'`k': convergence not achieved, skipped"
            continue
        }
        if _rc error _rc
        quietly predict double eta if fold == `k', xb
        quietly gen double d = 2*(FAIL*(max(-eta,0) + log1p(exp(-abs(eta)))) + (1-FAIL)*(max(eta,0) + log1p(exp(-abs(eta))))) if fold == `k'
        quietly summarize FAIL if fold == `k'
        local yb = r(mean)
        quietly gen double d0 = -2*(FAIL*ln(`yb') + (1-FAIL)*ln(1-`yb')) if fold == `k'
        quietly summarize d
        local D = r(sum)
        quietly summarize d0
        local args `args' `m'`k' `=1 - `D'/r(sum)'
        drop eta d d0
    }
}
pnum sec3_2_oos `args'

* 3.2 forward stepwise by AIC, as R's step() on glm(FAIL ~ 1) (Gaussian)
local in
unab out : SIG1-SIG200
quietly regress FAIL
local best = e(N)*ln(e(rss)/e(N)) + 2*(e(df_m) + 1)
while 1 {
    local bestv
    foreach v of local out {
        quietly regress FAIL `in' `v'
        local aic = e(N)*ln(e(rss)/e(N)) + 2*(e(df_m) + 1)
        if `aic' < `best' {
            local best = `aic'
            local bestv `v'
        }
    }
    if "`bestv'" == "" continue, break
    local in `in' `bestv'
    local out : list out - bestv
}
psc sec3_2_fwd_n `: word count `in''
regress FAIL `in'
pex sec3_2_fwd

* 3.3 logistic lasso: path and 5-fold CV of the Python script
import delimited using "$bds/csv/sc_lambda.csv", clear asdouble
mkmat lambda, matrix(L)
import delimited using "$bds/csv/sc_lasso.csv", clear asdouble case(preserve)
cvlam FAIL SIG1-SIG200, lambda(L) fold(fold) logit
local imin = r(imin)
local lmin = r(lmin)
local cvmin = r(cvmin)
local l1se = r(l1se)
lampath FAIL SIG1-SIG200, lambda(L) logit
lamnz, row(`imin')
pnum sec3_3_sc_cv lambda_min `lmin' cvm_min `cvmin' lambda_1se `l1se' cvm_sel `cvmin' nzero_sel r(nz)
plamcoef sec3_3_sc_min, row(`imin')

* 3.3 browser lasso (linear), 5-fold CV, coefficients at the 1se penalty
import delimited using "$bds/csv/browser_lambda.csv", clear asdouble
mkmat lambda, matrix(L)
import delimited using "$bds/csv/browser_lasso.csv", clear asdouble case(preserve)
cvlam lspend s1-s1000, lambda(L) fold(fold)
local i1se = r(i1se)
local lmin = r(lmin)
local cvmin = r(cvmin)
local l1se = r(l1se)
local cv1se = r(cv1se)
lampath lspend s1-s1000, lambda(L)
lamnz, row(`i1se')
pnum sec3_3_web_cv lambda_min `lmin' cvm_min `cvmin' lambda_1se `l1se' cvm_sel `cv1se' nzero_sel r(nz)
plamcoef sec3_3_web_1se, row(`i1se')

parity_close
