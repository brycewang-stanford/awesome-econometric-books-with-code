* Taddy, Business Data Science (2019), Chapter 9 -- Stata reference run.
* calhomes.R: lasso of log home values on location interactions, with and
* without standardization, and the out-of-sample loop (lasso part).
* Run ch09_nonparametrics.py first: it writes the design, folds, training
* sets and penalty paths to $bds/csv.
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
if "$bds" == "" global bds "~/.cache/bds-data"
parity_open ch09

foreach m in unstd std {
    import delimited using "$bds/csv/ca_lambda_`m'.csv", clear asdouble
    mkmat lambda, matrix(L`m')
}
forvalues i = 1/10 {
    import delimited using "$bds/csv/ca_lambda_oos`i'.csv", clear asdouble
    mkmat lambda, matrix(Lo`i')
}
import delimited using "$bds/csv/ca_oos_folds.csv", clear
gen long row = _n
tempfile f
save `f'
import delimited using "$bds/csv/ca_lasso.csv", clear asdouble case(preserve)
gen long row = _n
merge 1:1 row using `f', nogenerate
quietly ds y fold row fold*, not
local xx `r(varlist)'

* 9.2 lasso without and with standardization, 1se choice
foreach m in unstd std {
    local opt = cond("`m'" == "unstd", "unstd", "")
    local id = cond("`m'" == "unstd", "capen", "calasso")
    cvlam y `xx', lambda(L`m') fold(fold) `opt'
    local i1se = r(i1se)
    local lmin = r(lmin)
    local cvmin = r(cvmin)
    local l1se = r(l1se)
    local cv1se = r(cv1se)
    lampath y `xx', lambda(L`m') `opt'
    lamnz, row(`i1se')
    pnum sec9_2_`id'_cv lambda_min `lmin' cvm_min `cvmin' lambda_1se `l1se' cvm_sel `cv1se' nzero_sel r(nz)
    plamcoef sec9_2_`id'_1se, row(`i1se')
}

* out-of-sample: ten training sets of 5,000, CV-min lasso on each
local args
forvalues i = 1/10 {
    quietly cvlam y `xx' if fold`i' > 0, lambda(Lo`i') fold(fold`i')
    local imin = r(imin)
    quietly lampath y `xx' if fold`i' > 0, lambda(Lo`i')
    matrix b = _LB[`imin', 1...]
    matrix score double yh = b
    gen double e = y - yh
    quietly summarize e if fold`i' == 0
    local args `args' mse`i' `=r(Var)'
    drop yh e
}
pnum sec9_2_oos `args'

parity_close
