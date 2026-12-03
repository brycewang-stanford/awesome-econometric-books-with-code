* Colonescu, Principles of Econometrics with R, Chapter 2 (ch02.do).
clear all
do rp_setup.do
parity_open ch02

use "$rp/food.dta", clear
regress food_exp income
pex sec2_3
matrix V = e(V)
pnum sec2_6 varb1 V[2,2] varb2 V[1,1] covb1b2 V[1,2]
margins, at(income=(20 25 27))
pmg sec2_4

* 2.5: 50 subsamples (row numbers drawn by rp_data.py)
tempfile fd
gen row = _n
save `fd'
import delimited "$rp/sim_ch02_subsamples.csv", clear
merge m:1 row using `fd', keep(match) nogen
local s = 0
forvalues r = 1/50 {
    quietly regress food_exp income if rep == `r'
    local s = `s' + _b[income]
}
psc sec2_5_meanb2 `s'/50

* 2.7 quadratic and log-linear house-price models
use "$rp/br.dta", clear
gen sqft2 = sqft^2
regress price sqft2
pex sec2_7_quad
nlcom (2*_b[sqft2]*2000) (2*_b[sqft2]*4000) (2*_b[sqft2]*6000)
pnl sec2_7_slope
nlcom (2*_b[sqft2]*2000*2000/(_b[_cons]+_b[sqft2]*2000^2)) (2*_b[sqft2]*4000*4000/(_b[_cons]+_b[sqft2]*4000^2)) ///
      (2*_b[sqft2]*6000*6000/(_b[_cons]+_b[sqft2]*6000^2))
pnl sec2_7_elast
gen lprice = ln(price)
regress lprice sqft
pex sec2_7_loglin
quietly summarize price, detail
local pmed = r(p50)
nlcom (`pmed'*_b[sqft])
pnl sec2_7_dydx
nlcom (ln(`pmed') - _b[_cons])
pnl sec2_7_elast_med
nlcom (ln(100000) - _b[_cons]) (_b[sqft]*2000) (_b[sqft]*3000) (_b[sqft]*4000)
pnl sec2_7_elast_loglin

* 2.8 indicator variable
use "$rp/utown.dta", clear
quietly summarize price if utown == 0
local m0 = r(mean)
quietly summarize price if utown == 1
pnum sec2_8_means price0bar `m0' price1bar r(mean)
regress price utown
pex sec2_8

* 2.9 Monte Carlo (draws from rp_data.py)
import delimited "$rp/sim_ch02_mc.csv", clear
preserve
keep if rep == 0
gen x = cond(_n <= 20, 10, 20)
gen y = 100 + 10*x + 50*e
regress y x
pex sec2_9_one
restore
drop if rep == 0
rename i row
merge m:1 row using `fd', keepusing(income) nogen
rename income x
gen y = 100 + 10*x + 50*e
tempname P
postfile `P' double b2 using "`c(tmpdir)'/ch02mc.dta", replace
forvalues r = 1/1000 {
    quietly regress y x if rep == `r'
    post `P' (_b[x])
}
postclose `P'
use "`c(tmpdir)'/ch02mc.dta", clear
quietly summarize b2
pnum sec2_9_mc mb2 r(mean) seb2 r(sd)

parity_close
