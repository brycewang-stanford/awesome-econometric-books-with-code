* Chernozhukov et al., Applied Causal Inference Powered by ML and AI --
* module PM1 (ch01.do). Run ch01_linear_regression.py first: it writes the
* random draws, the train/test split and the lasso designs to $sim.
clear all
do cml_setup.do
parity_open ch01

* 1.1 overfitting
foreach p in 1000 500 50 {
    import delimited using "$sim/ch01_overfit_`p'.csv", clear asdouble
    quietly regress y x*, noconstant
    if `p' == 1000 pnum sec1_1_p`p' r2 e(r2)
    else pnum sec1_1_p`p' r2 e(r2) r2_adj e(r2_a)
}

* 1.2 in-sample fit on the training sample
import delimited using "$sim/ch01_split.csv", clear
tempfile split
gen long row = _n
save `split'
import delimited using "$cm/wage2015_subsample_inference.csv", clear asdouble
gen long row = _n
merge 1:1 row using `split', nogenerate

capture program drop fitstats
program define fitstats
    * fitstats <id>: R2, adjusted R2, MSE, adjusted MSE, number of coefficients
    local k = e(N) - e(df_r)
    pnum `1' r2 e(r2) r2_adj e(r2_a) mse e(rss)/e(N) mse_adj e(rss)/e(df_r) p `k'
end
capture program drop testfit
program define testfit
    * testfit <id>: MSE and R2 on the test sample (variance with divisor n)
    tempvar yh e2
    quietly predict double `yh' if train == 0
    quietly gen double `e2' = (lwage - `yh')^2 if train == 0
    quietly summarize `e2'
    local mse = r(mean)
    quietly summarize lwage if train == 0
    local v = r(Var)*(r(N)-1)/r(N)
    pnum `1' mse `mse' r2 1-`mse'/`v'
end

local base sex exp1 shs hsg scl clg mw so we i.occ2 i.ind2
local fctl shs hsg scl clg i.occ2 i.ind2 mw so we c.(exp1 exp2 exp3 exp4)#(c.shs c.hsg c.scl c.clg i.occ2 i.ind2 c.mw c.so c.we) exp1 exp2 exp3 exp4
quietly regress lwage `base' if train == 1
fitstats sec1_2_base
testfit sec1_3_base_test
quietly regress lwage sex `fctl' if train == 1
fitstats sec1_2_flex
testfit sec1_3_flex_test

* 1.4 means for everybody, men and women
local cols lwage sex shs hsg scl clg ad ne mw so we exp1
foreach g in all male female {
    local cond = cond("`g'" == "all", "", cond("`g'" == "male", "if sex == 0", "if sex == 1"))
    local args
    foreach v of local cols {
        quietly summarize `v' `cond'
        local args `args' `v' `=r(mean)'
    }
    pnum sec1_4_`g' `args'
}
quietly summarize lwage if sex == 1
local m1 = r(mean)
quietly summarize lwage if sex == 0
psc sec1_4_gap `m1' - r(mean)

* 1.5 no controls, flexible controls, partialling out (HC3)
regress lwage sex, vce(hc3)
pex sec1_5_nocontrol
regress lwage sex `fctl', vce(hc3)
local bsex = _b[sex]
pest sec1_5_control _b[sex] _se[sex]
quietly summarize lwage if sex == 1
local gap = r(mean)
quietly summarize lwage if sex == 0
local gap = `gap' - r(mean)
pnum sec1_5_oaxaca unexplained `bsex' explained `gap'-`bsex'
quietly regress lwage `fctl'
predict double ty, resid
quietly regress sex `fctl'
predict double td, resid
regress ty td, noconstant vce(hc3)
pex sec1_5_partial

* 1.3 the extra-flexible model in sample (design written by the script)
import delimited using "$sim/ch01_extra_full.csv", clear asdouble
quietly regress lwage z*
fitstats sec1_3_extra

* 1.6 partialling out with the rigorous lasso (lassopack)
capture program drop plasso
program define plasso
    * plasso: residuals of lwage and sex on w* by rlasso (lasso residuals)
    quietly rlasso lwage w*, robust lassopsi
    quietly predict double ry, resid lasso
    quietly rlasso sex w*, robust lassopsi
    quietly predict double rd, resid lasso
end
import delimited using "$sim/ch01_flex_design.csv", clear asdouble
plasso
regress ry rd, noconstant vce(hc3)
pex sec1_6_lasso

import delimited using "$sim/ch01_extra_design.csv", clear asdouble
plasso
regress ry rd, noconstant vce(hc3)
pest sec1_6_extra_lasso _b[rd] _se[rd]
regress ry rd, noconstant vce(robust)
pest sec1_6_extra_lasso_hc0 _b[rd] _se[rd]*sqrt((e(N)-1)/e(N))

parity_close
