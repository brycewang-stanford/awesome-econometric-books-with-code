* Chernozhukov et al., Applied Causal Inference Powered by ML and AI --
* module PM3 (ch03.do). Run ch03_nonlinear_prediction.py first: it writes
* the train/test split and the designs to $sim.
clear all
do cml_setup.do
parity_open ch03

capture program drop testfit
program define testfit
    * testfit <id> <prediction>: test MSE, its standard error, R2 (divisor n)
    tempvar e2
    quietly gen double `e2' = (y - `2')^2 if test == 1
    quietly summarize `e2'
    local mse = r(mean)
    local se = r(sd)*sqrt((r(N) - 1)/r(N))/sqrt(r(N))
    quietly summarize y if test == 1
    local r2 = 1 - `mse'/(r(Var)*(r(N) - 1)/r(N))
    pnum `1' mse `mse' se_mse `se' r2 `r2'
end

import delimited using "$sim/ch03_wage.csv", clear asdouble
foreach d in b f {
    local name = cond("`d'" == "b", "base", "flex")
    capture drop p*
    quietly regress y `d'* if test == 0
    quietly predict double p1 if test == 1
    testfit sec3_1_ols_`name' p1
    quietly rlasso y `d'* if test == 0, robust lassopsi
    quietly predict double p2, xb lasso
    testfit sec3_1_lasso_`name' p2
    quietly rlasso y `d'* if test == 0, robust
    quietly predict double p3, xb ols
    testfit sec3_1_postlasso_`name' p3
}

parity_close
