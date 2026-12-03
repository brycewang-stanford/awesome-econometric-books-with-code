* FPP, the Pythonic Way -- Chapter 5, the forecaster's toolbox (ch05.do).
* Run ch05_toolbox.py first (it writes the series to the cache).
clear all
do fp_setup.do
parity_open ch05

* 5.1 GDP per capita of Sweden: linear trend, 3 years ahead
fpload ch05_sweden
regress y trend
local n = _N
set obs `=`n' + 3'
replace trend = _n if _n > `n'
predict double fhat, xb
predict double sef, stdf
local df = e(df_r)
gen double l80 = fhat - invttail(`df', .1) * sef
gen double u80 = fhat + invttail(`df', .1) * sef
gen double l95 = fhat - invttail(`df', .025) * sef
gen double u95 = fhat + invttail(`df', .025) * sef
local names f se l80_ u80_ l95_ u95_
local k = 0
foreach v in fhat sef l80 u80 l95 u95 {
    local ++k
    local nm : word `k' of `names'
    forvalues j = 1/3 {
        pnum sec5_1_sweden `nm'`j' `v'[`=`n'+`j'']
    }
}

* 5.2 Simple forecasting methods: bricks, 1970Q1-2004Q4, 8 quarters
fpload ch05_bricks
foreach m in mean naive snaive drift {
    pbench sec5_2_bricks_`m', var(y) method(`m') h(8) period(4)
}

* Beer production, train 1992-2006, 14 quarters
fpload ch05_beer
preserve
keep if train == 1
foreach m in mean naive snaive {
    pbench sec5_2_beer_`m', var(y) method(`m') h(14) period(4)
}
restore

* Google closing price, train 2015, 19 trading days
fpload ch05_goog
count if train == 0
local hg = r(N)
preserve
keep if train == 1
foreach m in drift mean naive {
    pbench sec5_2_goog_`m', var(y) method(`m') h(`hg')
}

* 5.4 Portmanteau tests on the naive residuals (first differences)
gen double e = D.y
corrgram e, lags(10)
matrix Q = r(Q)
matrix AC = r(AC)
quietly count if e < .
local ne = r(N)
scalar bp = 0
forvalues k = 1/10 {
    pnum sec5_4_goog_lb q`k' Q[1,`k']
    scalar bp = bp + AC[1, `k']^2
    pnum sec5_4_goog_bp q`k' `ne'*bp
}

* 5.5 Naive intervals, 10 days
pbench sec5_5_goog_naive, var(y) method(naive) h(10)
restore

* 5.8 Accuracy: Google, 19 days, MASE with m = 1
foreach m in drift mean naive {
    pacc sec5_8_goog_`m', var(y) train(train) method(`m') h(`hg') mase(1)
}

* 5.9 Quantile and Winkler scores of the naive 80% interval, first test day
preserve
keep if train == 1
pbench x, var(y) method(naive) h(1) noexport
matrix F = r(F)
restore
quietly summarize y if train == 0 & t == `=`=_N' - `hg' + 1'
scalar y1 = r(mean)
scalar lo = F[1, 3]
scalar hi = F[1, 4]
scalar qs10 = 2 * cond(y1 < lo, .9 * (lo - y1), .1 * (y1 - lo))
scalar qs90 = 2 * cond(y1 < hi, .1 * (hi - y1), .9 * (y1 - hi))
scalar wink = hi - lo + 10 * max(lo - y1, 0) + 10 * max(y1 - hi, 0)
pnum sec5_9_goog_scores qs10 qs10 qs90 qs90 winkler wink

* 5.10 Cross-validation: drift from every origin with >= 3 obs, pooled RMSE
mata:
y = select(st_data(., "y"), st_data(., "train") :== 1)
n = rows(y)
R = J(8, 1, .)
for (H = 1; H <= 8; H++) {
    ss = 0; cnt = 0
    for (n0 = 3; n0 <= n - H; n0++) {
        b = (y[n0] - y[1]) / (n0 - 1)
        for (k = 1; k <= H; k++) {
            ss = ss + (y[n0 + k] - y[n0] - k * b)^2
            cnt++
        }
    }
    R[H] = sqrt(ss / cnt)
}
st_matrix("CV", R)
end
forvalues H = 1/8 {
    pnum sec5_10_goog_cv h`H' CV[`H',1]
}

* 5.6 Egg prices: drift on logs, 50 years, median and bias-adjusted mean
fpload ch05_eggs
pbench sec5_6_eggs_median, var(y) method(drift) h(50) lambda(0)
pbench x, var(y) method(drift) h(50) lambda(0) biasadj noexport
matrix F = r(F)
forvalues j = 1/50 {
    pnum sec5_6_eggs_mean f`j' F[`j',1]
}

* 5.8 Accuracy: beer, train to 2007Q4, 10 quarters, MASE with m = 4
fpload ch05_beer
foreach m in drift mean naive snaive {
    pacc sec5_8_beer_`m', var(y) train(train08) method(`m') h(10) period(4) mase(4)
}

parity_close
