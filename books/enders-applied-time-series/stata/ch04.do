* Enders, Applied Econometric Time Series (4th ed.), Chapter 4 (ch04.do).
clear all
do aets_setup.do
do aets_progs.do
parity_open ch04

* pages 210-216: real GDP
import delimited using "$csv/rgdp.csv", clear asdouble
gen t = _n
tsset t
gen double trend = t
gen double t2 = t^2
gen double t3 = t^3
regress rgdp trend t2 t3
pex sec4_210_cubic
predict double e, residuals
pacx sec4_210_acf_detrended e 24
gen double ly = ln(rgdp)
gen double dly = D.ly
pacx sec4_210_acf_dly dly 24
regress dly L.dly
pex sec4_210_ar1
predict double e1 if e(sample), residuals
plb sec4_210_ar1_q e1 1 4 8 12
regress dly trend L.ly L.dly
pex sec4_210_df
test L.ly trend
ptest sec4_210_phi3
test L.ly trend _cons
ptest sec4_210_phi2
* general-to-specific lag search
local lags 5
local signif 0.10
while `signif' > 0.05 {
    local lags = `lags' - 1
    quietly regress dly trend L.ly L(1/`lags').dly
    quietly test L`lags'.dly
    local signif = r(p)
    if `lags' == 1 local signif 0.01
}
regress dly trend L.ly L(1/`lags').dly
pex sec4_210_gts
psc sec4_210_gts_lags `lags'
dfuller ly, trend lags(1)
psc sec4_210_adf r(Zt)
dfgls ly, trend maxlag(1)
matrix R = r(results)
psc sec4_210_dfgls R[1,5]

* page 219: lag length
import delimited using "$csv/laglength.csv", clear asdouble
gen t = _n
tsset t
gen double dy = D.y
forvalues k = 1/4 {
    regress dy time L.y L(1/`k').dy if t >= 6
    pex sec4_219_lags`k'
    test _cons time L.y
    ptest sec4_219_lags`k'_phi2
    test time L.y
    ptest sec4_219_lags`k'_phi3
}

* pages 226-228: HEGY regression for M1
import delimited using "$csv/quarterly.csv", clear asdouble
gen t = _n
tsset t
gen double lx = ln(m1nsa)
gen double y1 = lx + L.lx + L2.lx + L3.lx
gen double y2 = -(lx - L.lx + L2.lx - L3.lx)
gen double y3 = -(lx - L2.lx)
gen double y4 = lx - L4.lx
gen double time = t
gen q = mod(t-1, 4) + 1
gen double s4 = q == 4
gen double s1 = q == 1
gen double s2 = q == 2
regress y4 time L.y1 L.y2 L.y3 L2.y3 L(1/10).y4
pex sec4_226_hegy
test L.y3 L2.y3
ptest sec4_226_hegy_f
regress y4 s4 s1 s2 time L.y1 L.y2 L.y3 L2.y3 L(1/8).y4
pex sec4_226_hegy_sea
test L.y3 L2.y3
ptest sec4_226_hegy_sea_f
test s4 s1 s2
ptest sec4_226_hegy_sea_fs

* pages 234-236: unit root and a break
import delimited using "$csv/break.csv", clear asdouble
gen t = _n
tsset t
gen double y = y1
gen double dy = D.y
gen double trend = t
gen double dummy = t > 50
gen double pulse = t == 51
quietly corrgram y, lags(6)
matrix A = r(AC)
forvalues j = 1/6 {
    pnum sec4_234_acf_y ac`j' A[1,`j']
}
quietly corrgram dy, lags(6)
matrix A = r(AC)
forvalues j = 1/6 {
    pnum sec4_234_acf_dy ac`j' A[1,`j']
}
regress dy L.y
pex sec4_234_df
regress dy L.y trend
pex sec4_234_df_trend
regress y dummy trend pulse L.y
pex sec4_234_perron
test L.y = 1
ptest sec4_234_perron_test

* pages 245-247: panel of real exchange rates
import delimited using "$csv/panel.csv", clear asdouble
gen t = _n
tsset t
local countries australia canada france germany japan netherlands uk us
local plags 5 6 3 1 3 1 1 3
gen double aver = 0
foreach c of local countries {
    replace aver = aver + ln(`c')/8
}
foreach kind in raw dm {
    local sum 0
    forvalues i = 1/8 {
        local c : word `i' of `countries'
        local k : word `i' of `plags'
        capture drop lx dlx
        if "`kind'" == "raw" gen double lx = ln(`c')
        else gen double lx = ln(`c') - aver
        gen double dlx = D.lx
        regress dlx L.lx L(1/`k').dlx
        local sfx = cond("`kind'" == "dm", "_dm", "")
        pex sec4_245_`c'`sfx'
        local sum = `sum' + _b[L.lx]/_se[L.lx]
    }
    local sfx = cond("`kind'" == "dm", "_dm", "")
    psc sec4_245_tbar`sfx' `sum'/8
}

* page 254: Hodrick-Prescott filter
import delimited using "$csv/real.csv", clear asdouble
gen t = _n
tsset t
foreach v in rgdp rcons rinv {
    gen double tr`v' = `v'/1000
    tsfilter hp c`v' = tr`v', trend(h`v') smooth(1600)
    gen double c2 = c`v'^2
    quietly summarize c2
    pnum sec4_254_hp_`v' trend1 h`v'[1] trend132 h`v'[132] trend264 h`v'[264] ssc r(sum)
    drop c2
}

parity_close
