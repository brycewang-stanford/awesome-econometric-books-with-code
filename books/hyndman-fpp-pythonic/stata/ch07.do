* FPP, the Pythonic Way -- Chapter 7, time series regression (ch07.do).
* Run ch07_regression.py first (it writes the series to the cache).
clear all
do fp_setup.do
parity_open ch07

* 7.1 US consumption expenditure
fpload ch07_us_change
regress Consumption Income
pex sec7_1_cons_income
regress Consumption Income Production Savings Unemployment
pex sec7_1_cons_full

* 7.3 Ljung-Box at lag 10 on the residuals
predict double e, residuals
wntestq e, lags(10)
pnum sec7_3_lb10 q r(stat)

* 7.5 Selection criteria over all 16 subsets of the predictors
local preds Income Production Savings Unemployment
forvalues mask = 0/15 {
    local cols
    forvalues b = 0/3 {
        if mod(floor(`mask' / 2^`b'), 2) local cols `cols' `: word `=`b'+1' of `preds''
    }
    quietly regress Consumption `cols'
    local T = e(N)
    local k = e(df_m)
    local adj = cond(`k' == 0, 0, e(r2_a))
    local aic = `T' * ln(e(rss) / `T') + 2 * (`k' + 2)
    local aicc = `aic' + 2 * (`k' + 2) * (`k' + 3) / (`T' - `k' - 3)
    local bic = `T' * ln(e(rss) / `T') + (`k' + 2) * ln(`T')
    tempvar h r cvt
    quietly predict double `h', hat
    quietly predict double `r', residuals
    quietly gen double `cvt' = (`r' / (1 - `h'))^2
    quietly summarize `cvt', meanonly
    local cv = r(mean)
    pnum sec7_5_subsets m`mask'_adjr2 `adj' m`mask'_cv `cv' m`mask'_aic `aic' ///
        m`mask'_aicc `aicc' m`mask'_bic `bic'
    if `mask' == 15 pnum sec7_5_criteria_full adjr2 `adj' cv `cv' aic `aic' aicc `aicc' bic `bic'
}

* 7.6 Scenarios: four quarters ahead
foreach s in increase decrease average extreme {
    fpload ch07_us_change
    local n = _N
    quietly set obs `=`n' + 4'
    if "`s'" == "increase" | "`s'" == "decrease" {
        local sg = cond("`s'" == "increase", 1, -1)
        quietly replace Income = `sg' in `=`n'+1'/l
        quietly replace Savings = `sg' * 0.5 in `=`n'+1'/l
        quietly replace Unemployment = 0 in `=`n'+1'/l
        regress Consumption Income Savings Unemployment
    }
    else {
        quietly summarize Income
        quietly replace Income = cond("`s'" == "average", r(mean), 12) in `=`n'+1'/l
        regress Consumption Income
    }
    ppred sec7_6_`s', from(`=`n'+1') h(4)
}

* 7.3 Spurious regression
fpload ch07_spurious
regress Passengers Production
pex sec7_3_spurious

* 7.4 Beer since 1992: trend + quarter dummies; trend + Fourier (K = 2)
fpload ch07_beer
gen double tr = t
gen q = mod(t - 1, 4) + 1
gen q2 = q == 2
gen q3 = q == 3
gen q4 = q == 4
regress y tr q2 q3 q4
pex sec7_4_beer_dummies
gen double s1 = sin(2 * _pi * t / 4)
gen double c1 = cos(2 * _pi * t / 4)
gen double c2 = cos(4 * _pi * t / 4)
regress y tr s1 c1 c2
pex sec7_4_beer_fourier

* 7.6 Beer: trend + Fourier K = 1, eight quarters ahead
local n = _N
set obs `=`n' + 8'
replace t = _n
replace tr = t
replace s1 = sin(2 * _pi * t / 4)
replace c1 = cos(2 * _pi * t / 4)
regress y tr s1 c1
ppred sec7_6_beer_fc, from(`=`n'+1') h(8)

* 7.7 Boston marathon: linear, exponential and piecewise linear trends
fpload ch07_boston
gen double tr = t
quietly summarize tr if ds == 1950
local k1 = r(mean)
quietly summarize tr if ds == 1980
local k2 = r(mean)
local n = _N
set obs `=`n' + 4'
replace tr = _n
gen double kn1 = max(tr - `k1', 0)
gen double kn2 = max(tr - `k2', 0)
regress y tr
pex sec7_7_boston_linear
predict double flin, xb
regress logy tr
pex sec7_7_boston_log
predict double flog, xb
regress y tr kn1 kn2
pex sec7_7_boston_piecewise
predict double fpw, xb
forvalues j = 1/4 {
    pnum sec7_7_boston_fc lin`j' flin[`=`n'+`j'']
}
forvalues j = 1/4 {
    pnum sec7_7_boston_fc exp`j' exp(flog[`=`n'+`j''])
}
forvalues j = 1/4 {
    pnum sec7_7_boston_fc pw`j' fpw[`=`n'+`j'']
}

parity_close
