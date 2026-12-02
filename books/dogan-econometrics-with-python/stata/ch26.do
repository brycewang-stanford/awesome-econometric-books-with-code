* Dogan and Taspinar, Introduction to Econometrics with Python, Chapter 26
* (Stock and Watson Ch. 16) -- orange juice prices and freezing degree days.
* The book's statsmodels HAC has no N/(N-K) factor: newey, then hc0 removes it.
clear all
do dg_setup.do
set type double
parity_open ch26

import delimited using "$dg/FrozenJuice.csv", clear asdouble
gen t = tm(1950m1) + _n - 1
format t %tm
tsset t
gen month = month(dofm(t))
gen rprice = price/ppi
gen dprice = 100*(ln(rprice) - ln(L.rprice))
psum sec26_1_summ price ppi fdd rprice dprice

gen dfdd = D.fdd
newey dprice L(0/18).fdd, lag(7)
hc0
pex sec26_2_model1
newey dprice L(0/17).dfdd L18.fdd, lag(7)
hc0
pex sec26_2_model2
newey dprice L(0/17).dfdd L18.fdd, lag(14)
hc0
pex sec26_2_model2_m14
newey dprice L(0/17).dfdd L18.fdd i.month, lag(7)
hc0
pex sec26_2_model3
testparm i.month
pnum sec26_3_month_F F r(F) p r(p)

* Subperiods as the book's code cuts them (each ends in November), lags
* taken within the subsample.
local a1 = tm(1950m1)
local b1 = tm(1966m11)
local a2 = tm(1967m1)
local b2 = tm(1983m11)
local a3 = tm(1984m1)
local b3 = tm(2000m11)
forvalues k = 1/3 {
    preserve
    keep if inrange(t, `a`k'', `b`k'')
    gen tt = _n
    tsset tt
    newey dprice L(0/17).dfdd L18.fdd, lag(7)
    hc0
    pex sec26_4_period`k'
    restore
}

parity_close
