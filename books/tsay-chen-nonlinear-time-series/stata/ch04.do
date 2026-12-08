* Tsay and Chen, Nonlinear Time Series Analysis, Chapter 4 (ch04.do).
* NTS's NNsetting(x, nfore, lags): the response from t = max(lags) + 1 of
* the series it is given; the last nfore rows are held out.
clear all
do nts_setup.do
parity_open ch04

* 4.1 Weekly crude oil price changes: AR(13) without a constant
ldcsv ch4_w_coilwti
gen double yt = D.coil
forvalues k = 1/13 {
    gen double L`k' = L`k'.yt
}
* yt starts at t = 2, so its 14th value is at t = 15
gen byte train = t >= 15 & t <= _N - 200
gen byte fore = t > _N - 200
regress yt L1-L13 if train, noconstant
pex ex4_1_oil_ar13
predict double yhat, xb
gen double er = yhat - yt
gen double er2 = er^2
gen double aer = abs(er)
quietly summarize er2 if fore
local mse = r(mean)
quietly summarize aer if fore
pnum ex4_1_oil_fore mse `mse' mae r(mean)

* 4.2 Walgreens TAQ: ordered probit on lags 1-3 (no lags of the response)
ldcsv taq_wba_cpch_feb06_2017
rename pc pr
forvalues c = 2/7 {
    gen double c`c' = cpch == `c'
}
local xs
forvalues k = 1/3 {
    foreach v in pr dur size c2 c3 c4 c5 c6 c7 {
        gen double `v'l`k' = L`k'.`v'
        local xs `xs' `v'l`k'
    }
}
oprobit cpch `xs' if t >= 4 & t <= _N - 2000, technique(nr) tolerance(1e-12) ltolerance(1e-14) nrtolerance(1e-10)
pex ex4_3_oprobit
pex ex4_3_cuts, eq(/)

* 4.4 Daily PM2.5 in Shanghai: lags 1-10 and 365-370 with a constant
ldcsv pm25
local xs
foreach k of numlist 1/10 365/370 {
    gen double L`k' = L`k'.pm25
    local xs `xs' L`k'
}
gen byte train = t >= 371 & t <= _N - 365
gen byte fore = t > _N - 365
regress pm25 `xs' if train
pex ex4_5_pm25_lm
predict double res if train, residuals
predict double yhat, xb
preserve
keep if train
tsset t
wntestq res, lags(400)
pnum ex4_5_pm25_lb Q400 r(stat) p400 r(p)
restore
gen double er = pm25 - yhat
gen double aer = abs(er)
gen double er2 = er^2
quietly summarize aer if fore
local mae = r(mean)
quietly summarize er2 if fore
pnum ex4_5_pm25_fore mae `mae' rmse sqrt(r(mean))

parity_close
