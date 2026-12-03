* Békés and Kézdi, Chapter 15 -- regression trees (ch15.do).
* Written for this port: the authors' code is R only (ch15-used-cars-cart.R).
* The sample, the 70% training split (draws of bk_sim.py) and the linear
* regressions the trees are compared with; no CART.
clear all
do bk_setup.do
parity_open ch15

use "$bk/used-cars_2cities_prep.dta", clear
generate rowid = _n
replace condition = "good" if condition=="NA"
keep if Hybrid==0
keep if fuel=="gas"
drop if condition=="new" | condition=="fair"
keep if price>=500 & price<=25000 & odometer<=100
drop if price<1000 & (condition=="like new" | age<8)
drop if transmission=="manual"
drop if type=="truck" | type=="pickup"
generate cond_excellent = condition=="excellent"
generate cond_good = condition=="good"
generate cond_likenew = condition=="like new"
generate cylind6 = cylinders=="6 cylinders"
generate chicago = area=="chicago"
generate agesq = age^2
generate odometersq = odometer^2
foreach v in price age odometer {
    quietly summarize `v', detail
    pnum ex15_1_summ N_`v' r(N) mean_`v' r(mean) sd_`v' r(sd) min_`v' r(min) p50_`v' r(p50) max_`v' r(max)
}
preserve
import delimited using "$bk/sim/ch15_split.csv", clear asdouble
tempfile u
save `u'
restore
merge 1:1 rowid using `u', keep(master match) nogen
sort u
generate train = _n <= floor(0.7*_N)
quietly count if train==1
local ntr = r(N)
quietly count if train==0
pnum ex15_1_split n_train `ntr' n_test r(N)

local m1 age
local m2 age odometer LE XLE SE cond_excellent cond_good cylind6 dealer chicago
local m3 age agesq odometer odometersq LE XLE SE cond_excellent cond_good cylind6 dealer chicago
forvalues i=1/3 {
    regress price `m`i'' if train==1
    pex ex15_2_linreg`i'
    predict p`i'
    generate e2_`i' = (price - p`i')^2
    quietly summarize e2_`i' if train==0
    pnum ex15_2_rmse linreg`i' sqrt(r(mean))
}

parity_close
