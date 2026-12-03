* Chernozhukov et al., Applied Causal Inference Powered by ML and AI --
* module AC1 (ch09.do). Run ch09_sensitivity_proxies.py first: it writes the
* Darfur design, the fold labels and the proxy-control simulation to $sim.
clear all
do cml_setup.do
parity_open ch09

* 9.1 Darfur: residuals on village dummies, OLS clustered by village
import delimited using "$cm/darfur.csv", clear asdouble
encode village, gen(vid)
local ctrl female age farmer_dar herder_dar pastvoted hhsize_darfur
foreach v in peacefactor directlyharmed `ctrl' {
    quietly regress `v' i.vid
    quietly predict double `v'R, resid
}
regress peacefactorR directlyharmedR femaleR ageR farmer_darR herder_darR pastvotedR hhsize_darfurR, vce(cluster vid)
pex sec9_1_model1
regress peacefactorR femaleR ageR farmer_darR herder_darR pastvotedR hhsize_darfurR, vce(cluster vid)
pex sec9_1_model2
regress directlyharmedR femaleR ageR farmer_darR herder_darR pastvotedR hhsize_darfurR, vce(cluster vid)
pex sec9_1_model3

* Cinelli-Hazlett sensitivity analysis, female as the benchmark
sensemakr peacefactor directlyharmed age farmer_dar herder_dar pastvoted hhsize_darfur female i.vid, ///
    treat(directlyharmed) benchmark(female) kd(1 2 3)
matrix B = e(bounds)
local args
forvalues k = 1/3 {
    foreach c in 3:r2dz_x 4:r2yz_dx 5:adjusted_estimate 6:adjusted_se 8:adjusted_lower_CI 9:adjusted_upper_CI {
        tokenize `c', parse(":")
        local args `args' kd`k'_`3' `=B[`k', `1']'
    }
}
pnum sec9_1_sensemakr estimate e(treat_coef) se e(treat_se) t e(treat_coef)/e(treat_se) ///
    partial_r2_yd e(r2yd_x) rv_q e(rv_q) rv_qa e(rv_qa)
pnum sec9_1_sensemakr_kd `args'

* double lasso on the third-order interactions (lassopack, post=False)
capture program drop bounds
program define bounds, rclass
    * bounds <yres> <dres>: the notebook's DML sensitivity bounds, eta_y^2 = .16, eta_a^2 = .01
    tempvar a b c e f
    quietly gen double `a' = `1'*`2'
    quietly gen double `b' = `2'^2
    quietly summarize `a'
    local m1 = r(mean)
    quietly summarize `b'
    local nusq = r(mean)
    local n = r(N)
    local th = `m1'/`nusq'
    quietly gen double `c' = (`1' - `2'*`th')^2
    quietly summarize `c'
    local sig = r(mean)
    local S = sqrt(`sig'/`nusq')
    local k = sqrt((.01/(1 - .01))*.16)
    local err = `S'*`k'
    quietly gen double `e' = (`1' - `2'*`th')*`2'/`nusq'
    quietly gen double `f' = (`k'/(2*`S'))*(-(`sig'/`nusq'^2)*(`b' - `nusq') + (`c' - `sig')/`nusq')
    tempvar p m
    quietly gen double `p' = (`e' + `f')^2
    quietly gen double `m' = (`e' - `f')^2
    quietly summarize `p'
    local sp = sqrt(r(mean)/`n')
    quietly summarize `m'
    local sm = sqrt(r(mean)/`n')
    local z = invnormal(.975)
    return scalar lower = `th' - `err'
    return scalar upper = `th' + `err'
    return scalar lower_ci = `th' - `err' - `z'*`sm'
    return scalar upper_ci = `th' + `err' + `z'*`sp'
end

import delimited using "$sim/ch09_darfur_design.csv", clear asdouble
encode village, gen(vid)
quietly rlasso y c*, robust lassopsi
predict double resy, resid lasso
quietly rlasso d c*, robust lassopsi
predict double resd, resid lasso
regress resy resd, vce(cluster vid)
local b = _b[resd]
local se = _se[resd]
predict double eps, resid
gen double e2 = eps^2
gen double d2 = resd^2
quietly summarize e2
local vr = r(mean)
quietly summarize d2
local vr = `vr'/r(mean)
local kappa = (.16*.01)/(1 - .01)
foreach v in y d {
    quietly summarize `v'
    local v`v' = r(Var)
    quietly summarize res`v'
    local r2`v' = 1 - r(Var)/`v`v''
}
pest sec9_1_double_lasso `b' `se' r2_y `r2y' r2_d `r2d' bias sqrt(`kappa'*`vr')
bounds resy resd
pnum sec9_1_bounds_lasso lower r(lower) upper r(upper) lower_ci r(lower_ci) upper_ci r(upper_ci)

* cross-fitted (10 folds) with the rigorous lasso on the six residuals
tempfile base
save `base'
import delimited using "$sim/ch09_darfur_folds.csv", clear
gen long row = _n
tempfile fo
save `fo'
use `base', clear
gen long row = _n
merge 1:1 row using `fo', nogenerate
local Z c1 c2 c3 c4 c5 c6
gen double cy = .
gen double cd = .
forvalues k = 1/10 {
    foreach v in y d {
        capture drop p
        quietly rlasso `v' `Z' if fold != `k', robust lassopsi
        quietly predict double p if fold == `k', xb lasso
        quietly replace c`v' = `v' - p if fold == `k'
    }
}
regress cy cd, vce(cluster vid)
local b = _b[cd]
local se = _se[cd]
gen double cy2 = cy^2
gen double cd2 = cd^2
quietly summarize cy2
local ry = sqrt(r(mean))
quietly summarize cd2
local rd = sqrt(r(mean))
bounds cy cd
pest sec9_1_dml_lasso `b' `se' rmse_y `ry' rmse_d `rd' lower r(lower) upper r(upper) ///
    lower_ci r(lower_ci) upper_ci r(upper_ci)

* 9.2 proxy controls: least squares partialling out on 3 folds, then IV
import delimited using "$sim/ch09_proxy.csv", clear asdouble
foreach v in y d q s {
    gen double r`v' = .
    forvalues k = 1/3 {
        capture drop p
        quietly regress `v' x* if fold != `k'
        quietly predict double p if fold == `k'
        quietly replace r`v' = `v' - p if fold == `k'
    }
}
ivregress 2sls ry rd (rs = rq), noconstant vce(robust)
local b = _b[rd]
local se = _se[rd]
gen double e2 = ry^2
quietly summarize e2
local a1 = sqrt(r(mean))
quietly replace e2 = (rd^2 + rs^2)/2
quietly summarize e2
local a2 = sqrt(r(mean))
quietly replace e2 = (rd^2 + rq^2)/2
quietly summarize e2
pest sec9_2_proxy_ols `b' `se' rmse_y `a1' rmse_w `a2' rmse_v sqrt(r(mean))

parity_close
