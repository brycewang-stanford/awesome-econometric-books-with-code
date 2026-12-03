* Békés and Kézdi, Chapter 13 -- a framework for prediction (ch13.do).
* After the authors' ch13-used-cars.do. crossfold is replaced by the same
* computation on the folds drawn in bk_sim.py.
clear all
do bk_setup.do
parity_open ch13

do bk_cars.do
foreach v in condition drive dealer area {
    pstat ex13_1_by_`v' price, stats(N mean) by(`v')
}

local M1 age agesq
local M2 age agesq odometer
local M3 age agesq odometer odometersq LE cond_excellent cond_good dealer
local M4 age agesq odometer odometersq LE XLE SE cond_likenew cond_excellent cond_good dealer cylind6
local M5 age agesq odometer odometersq LE XLE SE cond_likenew cond_excellent cond_good dealer cylind6  c.age##c.odometer c.age##c.odometersq i.LE##c.age i.XLE##c.age i.SE##c.age i.cond_likenew##c.age i.cond_excellent##c.age i.cond_good##c.age i.dealer##c.age i.cylind6##c.age
forvalues i=1/5 {
    regress price `M`i'', robust
    pex ex13_2_m`i'
}
forvalues i=1/5 {
    quietly regress price `M`i'', robust
    local r2 = e(r2)
    local rmse = e(rmse)
    quietly estat ic
    matrix out=r(S)
    pnum ex13_2_fit r2_M`i' `r2' rmse_M`i' `rmse' bic_M`i' out[1,6]
}

* ---- prediction for a new car
preserve
local nplus1=_N+1
set obs `nplus1'
replace age=10 if _n==`nplus1'
replace agesq=age^2 if _n==`nplus1'
replace odometer=12 if _n==`nplus1'
replace odometersq=odometer^2 if _n==`nplus1'
replace LE=1 if _n==`nplus1'
replace XLE=0 if _n==`nplus1'
replace SE=0 if _n==`nplus1'
replace cond_likenew=0 if _n==`nplus1'
replace cond_excellent=1 if _n==`nplus1'
replace cond_good=0 if _n==`nplus1'
replace cylind6=0 if _n==`nplus1'
replace dealer=0 if _n==`nplus1'
foreach m in 1 3 {
    regress price `M`m''
    predict pM`m' if _n==`nplus1'
    predict pM`m'_spe if _n==`nplus1', stdf
    local p = pM`m'[`nplus1']
    local s = pM`m'_spe[`nplus1']
    pnum ex13_3_pred_m`m' p `p' spe `s' 80lo `p'-1.28*`s' 80hi `p'+1.28*`s' 95lo `p'-1.96*`s' 95hi `p'+1.96*`s'
}
restore

* ---- four-fold cross-validation on the shared folds
preserve
import delimited using "$bk/sim/ch13_folds.csv", clear asdouble
tempfile folds
save `folds'
restore
merge 1:1 rowid using `folds', keep(master match) nogen
forvalues i=1/5 {
    local mse_M`i' = 0
    forvalues k=1/4 {
        quietly regress price `M`i'' if fold!=`k', robust
        quietly predict phat
        quietly generate e2 = (price-phat)^2
        quietly summarize e2 if fold==`k'
        pnum ex13_4_cv M`i'_f`k' sqrt(r(mean))
        local mse_M`i' = `mse_M`i'' + r(mean)
        drop phat e2
    }
}
forvalues i=1/5 {
    pnum ex13_4_cv M`i'_avg sqrt(`mse_M`i''/4)
}

parity_close
