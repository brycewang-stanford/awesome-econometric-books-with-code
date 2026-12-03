* ISLP, lab of Chapter 3 (linear regression) -- Stata reference run (ch03.do).
clear all
do isl_setup.do
parity_open ch03

use "$isl/Boston.dta", clear
regress medv lstat
pex sec3_6_2_lstat
local N = _N
set obs `=`N'+3'
replace lstat = 5 in `=`N'+1'
replace lstat = 10 in `=`N'+2'
replace lstat = 15 in `=`N'+3'
predict double fit, xb
predict double sp, stdp
predict double sf, stdf
local t = invttail(e(df_r), 0.025)
local args
forvalues j = 1/3 {
    local i = `N' + `j'
    local args `args' fit`j' fit[`i'] ci_lo`j' fit[`i']-`t'*sp[`i'] ci_hi`j' fit[`i']+`t'*sp[`i'] pi_lo`j' fit[`i']-`t'*sf[`i'] pi_hi`j' fit[`i']+`t'*sf[`i']
}
pnum sec3_6_2_predict `args'
drop in `=`N'+1'/l
predict double h, leverage
generate long pos = _n - 1
gsort -h
pnum sec3_6_2_leverage argmax pos[1] max h[1]
sort pos

regress medv lstat age
pex sec3_6_3_lstat_age
regress medv crim zn indus chas nox rm age dis rad tax ptratio lstat
pex sec3_6_3_all
pnum sec3_6_4_fit r2 e(r2) rse e(rmse)
estat vif
local all crim zn indus chas nox rm age dis rad tax ptratio lstat
local args
foreach v of local all {
    local others : list all - v
    quietly regress `v' `others'
    local args `args' `v' `=1/(1-e(r2))'
}
pnum sec3_6_4_vif `args'
regress medv crim zn indus chas nox rm dis rad tax ptratio lstat
pex sec3_6_3_minus_age

regress medv c.lstat##c.age
pex sec3_6_5_interaction

mata: isl_store(isl_poly(st_data(., "lstat"), 2), "lstat_p")
regress medv lstat_p1 lstat_p2 age
pex sec3_6_6_poly2
test lstat_p2
psc sec3_6_6_anova r(F)

use "$isl/Carseats.dta", clear
regress Sales i.ShelveLoc i.Urban i.US CompPrice Income Advertising Population Price Age Education c.Income#c.Advertising c.Price#c.Age
pex sec3_6_7_carseats

parity_close
