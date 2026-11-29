* Stock and Watson 4e, Chapter 15 -- time series regression and forecasting.
* The authors' programs are in RATS (ch15_replication_files.rpf and
* Beat_Market.rpf); this do-file translates them for the Stata reference run.
* RATS robust standard errors are HC0 (stata/hc0.ado).
clear all
do sw_setup.do
parity_open ch15

* Box: Can you beat the market?
infile year month exreturn ln_divyield using "$sw/Stock_Returns_1931_2002.asc", clear
gen m = ym(year, month)
format m %tm
tsset m
foreach p in 1 2 4 {
    local lags L.exreturn
    forvalues j = 2/`p' {
        local lags `lags' L`j'.exreturn
    }
    regress exreturn `lags' if tin(1960m1, 2002m12), vce(robust)
    hc0
    pex sec15_1_ar`p'
    pnum sec15_1_ar`p'_fit r2a e(r2_a)
    test `lags'
    pnum sec15_1_ar`p'_F F r(F) p r(p)
}

* Quarterly data; the monthly series are averaged within the quarter
import excel "$sw/us_macro_monthly.xlsx", firstrow clear
gen q = qofd(freq)
collapse (mean) GS10 TB3MS UNRATE EXUSUK, by(q)
tempfile monthly
save `monthly'
import excel "$sw/us_macro_quarterly.xlsx", firstrow clear
gen q = qofd(freq)
merge 1:1 q using `monthly', nogenerate
format q %tq
tsset q
gen double y = ln(GDPC1)
gen double ygrowth = 400*D.y
gen double rspread = GS10 - TB3MS
gen double ln_jap_ip = ln(JAPAN_IP)
gen trend = q - tq(1956q4)

summarize ygrowth if tin(1960q1, 2017q4)
pnum sec15_2_stats mean r(mean) var r(Var) N r(N)
corrgram ygrowth if tin(1960q1, 2017q4), lags(4)
matrix ac = r(AC)
pnum sec15_2_acf r1 ac[1,1] r2 ac[1,2] r3 ac[1,3] r4 ac[1,4]

forvalues p = 1/2 {
    regress ygrowth L(1/`p').ygrowth if tin(1962q1, 2017q3), vce(robust)
    hc0
    pex sec15_3_ar`p'
    pnum sec15_3_ar`p'_fit r2a e(r2_a) ser e(rmse)
    scalar fcst = _b[_cons] + _b[L.ygrowth]*ygrowth[tq(2017q3) - tq(1955q1) + 1]
    if `p' == 2 scalar fcst = fcst + _b[L2.ygrowth]*ygrowth[tq(2017q2) - tq(1955q1) + 1]
    pnum sec15_3_ar`p'_forecast f scalar(fcst)
}
regress ygrowth L(1/2).ygrowth L.rspread if tin(1962q1, 2017q3), vce(robust)
hc0
pex sec15_4_adl21
pnum sec15_4_adl21_fit r2a e(r2_a) ser e(rmse)
regress ygrowth L(1/2).ygrowth L(1/2).rspread if tin(1962q1, 2017q3), vce(robust)
hc0
pex sec15_4_adl22
pnum sec15_4_adl22_fit r2a e(r2_a) ser e(rmse)
test L.rspread L2.rspread
pnum sec15_4_adl22_granger F r(F) p r(p)

* Pseudo out-of-sample forecasts of the AR(1) and AR(2)
gen double e1 = .
gen double e2 = .
local last = tq(2017q3)
forvalues t = `=tq(2006q4)'/`last' {
    forvalues p = 1/2 {
        quietly regress ygrowth L(1/`p').ygrowth if q >= tq(1962q1) & q <= `t'
        quietly predict double f, xb
        quietly replace e`p' = ygrowth - f if q == `t' + 1
        drop f
    }
}
forvalues p = 1/2 {
    summarize e`p'
    pnum sec15_5_poos_ar`p' mean r(mean) var r(Var)
    gen double se`p' = e`p'^2
    summarize se`p'
    pnum sec15_5_msfe_ar`p' mean r(mean) var r(Var)
}

* Lag length selection
forvalues k = 1/2 {
    forvalues p = 0/6 {
        local rhs
        if `p' > 0 & `k' == 1 local rhs L(1/`p').ygrowth
        if `p' > 0 & `k' == 2 local rhs L(1/`p').ygrowth L(1/`p').rspread
        quietly regress ygrowth `rhs' if tin(1962q1, 2017q3)
        local nreg = e(df_m) + 1
        pnum sec15_6_k`k'_p`p' ssrT e(rss)/e(N) bic ln(e(rss)/e(N))+`nreg'*ln(e(N))/e(N) ///
            aic ln(e(rss)/e(N))+`nreg'*2/e(N) r2 e(r2)
    }
}

* Unemployment and Japanese industrial production
regress UNRATE ln_jap_ip if tin(1962q1, 1985q4)
pex sec15_7_first
regress UNRATE ln_jap_ip if tin(1986q1, 2017q4)
pex sec15_7_second

* Dickey-Fuller regression for log GDP
regress D.y trend L.y L.D.y L2.D.y if tin(1962q1, 2017q3)
pex sec15_8_df

* QLR statistic: break in the intercept and the lags of the term spread
local first = tq(1962q1)
local last = tq(2017q3)
local skip = floor(0.15*(`last' - `first'))
scalar qlr = 0
forvalues t3 = `=`first'+`skip'+1'/`=`last'-`skip'-1' {
    capture drop dc d1 d2
    gen dc = q > `t3'
    gen double d1 = dc*L.rspread
    gen double d2 = dc*L2.rspread
    quietly regress ygrowth L(1/2).ygrowth L(1/2).rspread dc d1 d2 if tin(1962q1, 2017q3), vce(robust)
    quietly hc0
    quietly test dc d1 d2
    scalar F = r(F)*e(df_r)/e(N)
    if F > qlr {
        scalar qlr = F
        scalar qdate = `t3' + 1
    }
}
pnum sec15_9_qlr qlr qlr break_date qdate

* Pseudo out-of-sample ADL(2,2) forecasts, Figure 15.6
gen double fe = .
forvalues t = `=tq(2002q4)'/`=tq(2017q3)' {
    quietly regress ygrowth L(1/2).ygrowth L(1/2).rspread if q >= tq(1981q1) & q <= `t'
    quietly predict double f, xb
    quietly replace fe = ygrowth - f if q == `t' + 1
    drop f
}
gen double fe2 = fe^2
local k = 0
foreach range in "2003q1 2017q4" "2003q1 2007q4" "2008q1 2017q4" "2008q1 2008q4" {
    local ++k
    tokenize `range'
    summarize fe if tin(`1', `2')
    pnum sec15_10_err`k' mean r(mean) sd r(sd)
    summarize fe2 if tin(`1', `2')
    pnum sec15_10_msfe`k' mean r(mean)
}
regress ygrowth L(1/2).ygrowth L(1/2).rspread if tin(1981q1, 2002q4), vce(robust)
hc0
pex sec15_10_adl

parity_close
