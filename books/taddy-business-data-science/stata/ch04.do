* Taddy, Business Data Science (2019), Chapter 4 -- Stata reference run.
* credit.R: logistic lasso on the naref design with all two-way
* interactions, 5-fold CV, error rates at the 1/5 rule, ROC areas in and out
* of sample. Run ch04_classification.py first: it writes the design, the
* folds, the penalty path and the half-sample split to $bds/csv.
* Packages: lassopack (lassologit).
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
if "$bds" == "" global bds "~/.cache/bds-data"
parity_open ch04

import delimited using "$bds/csv/credit_test.csv", clear
gen long row = _n
tempfile t
save `t'
import delimited using "$bds/csv/credit_lambda.csv", clear asdouble
mkmat lambda, matrix(L)
import delimited using "$bds/csv/credit_lasso.csv", clear asdouble case(preserve)
gen long row = _n
merge 1:1 row using `t', nogenerate
quietly ds Default fold row test, not
local x `r(varlist)'
di "design: `: word count `x'' columns"

* 4.2 logistic lasso, 5-fold CV on the path of the Python script
cvlam Default `x', lambda(L) fold(fold) logit
local imin = r(imin)
matrix C = r(cvm)
pnum sec4_2_credit_cv lambda_min r(lmin) cvm_min r(cvmin) lambda_1se r(l1se) oos_r2 1-C[`imin',1]/C[1,1]

* in-sample probabilities at the CV minimum, error rates at the 1/5 rule
lampath Default `x', lambda(L) logit
matrix b = _LB[`imin', 1...]
matrix score double eta = b
gen double p = invlogit(eta)
quietly summarize p
local mp = r(mean)
quietly count if p > 1/5
local pos = r(N)
quietly count if p < 1/5
local neg = r(N)
quietly count if p > 1/5 & Default == 0
local fp = r(N)
quietly count if p < 1/5 & Default == 1
local fn = r(N)
quietly count if p > 1/5 & Default == 1
local tp = r(N)
quietly count if p < 1/5 & Default == 0
local tn = r(N)
quietly count if Default == 1
local d1 = r(N)
quietly count if Default == 0
local d0 = r(N)
pnum sec4_2_credit_rates mean_p `mp' fpr `fp'/`pos' fnr `fn'/`neg' sensitivity `tp'/`d1' specificity `tn'/`d0'

* ROC areas (DeLong standard errors): in sample, and out of sample after a
* refit on the training half at the same penalty
roctab Default p
local auc_in = r(area)
local se_in = r(se)
lampath Default `x' if test == 0, lambda(L) logit
matrix b = _LB[`imin', 1...]
matrix score double eta_h = b if test == 1
gen double p_h = invlogit(eta_h)
roctab Default p_h if test == 1
pnum sec4_2_credit_auc auc_in `auc_in' se_in `se_in' auc_oos r(area) se_oos r(se)

* 4.1 forensic glass (glass.R): k nearest neighbours on the standardized
* chemistry, trained without the ten test rows drawn by the Python script;
* group shares as priors (knn's majority vote), a tied vote to the group of
* the nearest tied neighbour. Groups 1-6 in alphabetical order.
import delimited using "$bds/csv/fgl_knn.csv", clear asdouble case(preserve)
encode type, generate(g)
local chem RI Na Mg Al Si K Ca Ba Fe
local args1
local args5
foreach k in 1 5 {
    discrim knn `chem' if test == 0, k(`k') group(g) priors(proportional) ties(nearest) notable
    predict byte c`k' if test == 1, classification
    predict double pr`k'_* if test == 1, pr
}
local i = 0
local argp
forvalues r = 1/`=_N' {
    if test[`r'] == 1 {
        local ++i
        local args1 `args1' k1_r`i' c1[`r']
        local args5 `args5' k5_r`i' c5[`r']
        forvalues j = 1/6 {
            local argp `argp' r`i'_g`j' pr5_`j'[`r']
        }
    }
}
pnum sec4_1_glass_knn `args1' `args5'
pnum sec4_1_glass_knn5_post `argp'

parity_close
