* Hanck, Arnold, Gerber and Schmelzer, Introduction to Econometrics with R,
* Chapter 14 -- time series regression and forecasting (ch14.do). R's
* sandwich() is HC0: regress, vce(robust) followed by hc0.ado. Simulated
* data are the ones ch14_time_series_forecasting.py writes to $hk/sim.
clear all
do hk_setup.do
parity_open ch14

* 14.1 forecasting with the class-size regression
import delimited "$hk/CASchools.csv", asdouble clear
gen double STR = students/teachers
gen double score = (read + math)/2
regress score STR
pex sec14_1_mod
psc sec14_1_pred _b[_cons] + 25*_b[STR]

* 14.2 the quarterly macro data; GDP from 1960 on, the term spread to 2012
import excel "$hk/us_macro_quarterly.xlsx", firstrow clear
rename A Date
gen q = yq(real(substr(Date, 1, 4)), real(substr(Date, 6, 2)))
format q %tq
tsset q
gen double GDP = GDPC96 if q >= tq(1960q1)
gen double g = 400*ln(GDP/L.GDP)
gen double ts = GS10 - TB3MS if inrange(q, tq(1960q1), tq(2012q4))
gen double tdec = year(dofq(q)) + (quarter(dofq(q)) - 1)/4

* growth rates within the window 2011:Q3-2013:Q1
gen double gw = 400*ln(GDP/L.GDP) if inrange(q, tq(2011q4), tq(2013q1))
local args
foreach t in 2011q4 2012q1 2012q2 2012q3 2012q4 2013q1 {
    quietly summarize gw if q == tq(`t')
    local T = upper("`t'")
    local args `args' `T' `=r(mean)'
}
pnum sec14_2_quants `args'
corrgram g if q >= tq(1960q2), lags(4)
pnum sec14_2_acf_gdp ac1 r(ac1) ac2 r(ac2) ac3 r(ac3) ac4 r(ac4)
preserve
import delimited "$hk/NYSESW.csv", asdouble clear
gen t = _n
tsset t
gen double ret = dat/L.dat - 1
corrgram ret, lags(10)
local args
forvalues k = 1/10 {
    local args `args' ac`k' r(ac`k')
}
pnum sec14_2_acf_nyse `args'
restore

* 14.3 AR(1) by hand on 1962:Q2-2012:Q4 with HC1; AR(2) on 1962:Q4-2012:Q4 with HC0
regress g L.g if tin(1962q2, 2012q4), vce(robust)
pex sec14_3_ar1
quietly summarize g if q == tq(2012q4)
scalar fc = _b[_cons] + _b[L.g]*r(mean)
quietly summarize g if q == tq(2013q1)
pnum sec14_3_ar1_fc forecast scalar(fc) error scalar(fc)-`r(mean)' r2 e(r2) ser e(rmse)
regress g L.g L2.g if tin(1962q4, 2012q4), vce(robust)
hc0
pex sec14_3_ar2
scalar r2_ar2 = e(r2)
scalar a2_ar2 = e(r2_a)
scalar ser_ar2 = e(rmse)
quietly summarize g if q == tq(2012q4)
scalar fc = _b[_cons] + _b[L.g]*r(mean)
quietly summarize g if q == tq(2012q3)
scalar fc = fc + _b[L2.g]*r(mean)
quietly summarize g if q == tq(2013q1)
pnum sec14_3_ar2_fc forecast scalar(fc) error `r(mean)'-scalar(fc) r2 scalar(r2_ar2) ser scalar(ser_ar2)

* 14.5 ADL(2,1) and ADL(2,2) on 1962:Q1-2012:Q4 with HC0, forecasts for 2013:Q1
foreach v in g ts {
    quietly summarize `v' if q == tq(2012q4)
    scalar `v'1 = r(mean)
    quietly summarize `v' if q == tq(2012q3)
    scalar `v'2 = r(mean)
}
quietly summarize g if q == tq(2013q1)
scalar act = r(mean)
regress g L.g L2.g L.ts if tin(1962q1, 2012q4), vce(robust)
hc0
pex sec14_5_adl21
scalar a2_adl21 = e(r2_a)
scalar ser_adl21 = e(rmse)
scalar f21 = _b[_cons] + _b[L.g]*scalar(g1) + _b[L2.g]*scalar(g2) + _b[L.ts]*scalar(ts1)
regress g L.g L2.g L.ts L2.ts if tin(1962q1, 2012q4), vce(robust)
hc0
pex sec14_5_adl22
scalar a2_adl22 = e(r2_a)
scalar ser_adl22 = e(rmse)
scalar f22 = _b[_cons] + _b[L.g]*scalar(g1) + _b[L2.g]*scalar(g2) + _b[L.ts]*scalar(ts1) + _b[L2.ts]*scalar(ts2)
test L.ts L2.ts
psc sec14_5_F r(F)
pnum sec14_5_forecasts adl21_forecast scalar(f21) adl21_error scalar(act)-scalar(f21) adl22_forecast scalar(f22) adl22_error scalar(act)-scalar(f22)
pnum sec14_5_fit adjr2_ar2 scalar(a2_ar2) adjr2_adl21 scalar(a2_adl21) adjr2_adl22 scalar(a2_adl22) ser_ar2 scalar(ser_ar2) ser_adl21 scalar(ser_adl21) ser_adl22 scalar(ser_adl22)

* 14.6 BIC of AR(p) models of growth on 1962:Q2-2012:Q4 (lags within that
* window) and of ADL(p,p) models on 1962:Q1-2012:Q4
gen double gl = g if inrange(q, tq(1962q2), tq(2012q4))
local args
forvalues p = 0/6 {
    if `p' == 0 regress gl
    else regress gl L(1/`p').gl
    local args `args' p`p' `=ln(e(rss)/e(N))+e(rank)*ln(e(N))/e(N)'
}
pnum sec14_6_bic_ar `args'
local args
forvalues p = 1/12 {
    regress g L(1/`p').g L(1/`p').ts if tin(1962q1, 2012q4)
    local args `args' p`p' `=ln(e(rss)/e(N))+e(rank)*ln(e(N))/e(N)'
}
pnum sec14_6_bic_adl `args'

* 14.7 spurious regression of unemployment on Japanese industrial production
gen double JP = ln(JAPAN_IP)
regress UNRATE JP if tin(1962q1, 1985q4), vce(robust)
hc0
pex sec14_7_unemp1
regress UNRATE JP if tin(1986q1, 2012q4), vce(robust)
hc0
pex sec14_7_unemp2

* ADF regressions for log GDP 1962-2012: the book's dynlm formula (its
* "diff(L(LogGDP), 2)" is lnGDP[t-1] - lnGDP[t-3]) and ur.df's
gen double z = ln(GDP) if inrange(q, tq(1962q1), tq(2012q4))
gen double trend = q - tq(1962q1) + 1
gen double tt = trend - 1
gen double d2lag = L.z - L3.z
regress D.z trend L.z LD.z d2lag
pex sec14_7_adf_book
regress D.z L.z tt LD.z L2D.z
pex sec14_7_adf_urdf
test _cons L.z tt
scalar phi2 = r(F)
test L.z tt
scalar phi3 = r(F)
dfuller z, trend lags(2)
pnum sec14_7_adf_stats tau3 r(Zt) phi2 scalar(phi2) phi3 scalar(phi3)

* 14.8 QLR test: break dummy interacted with the intercept and the spread lags
scalar qlr = 0
scalar qdate = .
forvalues i = 0/140 {
    local tau = 1970 + `i'/4
    capture drop D Dts1 Dts2
    gen double D = tdec > `tau'
    gen double Dts1 = D*L.ts
    gen double Dts2 = D*L2.ts
    quietly regress g L.g L2.g D L.ts L2.ts Dts1 Dts2 if tin(1962q1, 2012q4), vce(robust)
    hc0
    quietly test D Dts1 Dts2
    if r(F) > scalar(qlr) {
        scalar qlr = r(F)
        scalar qdate = `tau'
    }
}
pnum sec14_8_qlr QLR scalar(qlr) date scalar(qdate)

* pseudo out-of-sample forecasts, ADL(2,2) from 1981:Q1: the book's code
* (lags swapped) and with the lags in place
gen double fbook = .
gen double fright = .
gen double ser = .
forvalues e = `=tq(2002q4)'/`=tq(2012q3)' {
    quietly regress g L.g L2.g L.ts L2.ts if inrange(q, tq(1981q1), `e')
    quietly replace ser = e(rmse) if q == `e' + 1
    foreach v in g ts {
        quietly summarize `v' if q == `e'
        local `v'0 = r(mean)
        quietly summarize `v' if q == `e' - 1
        local `v'm = r(mean)
    }
    quietly replace fbook = _b[_cons] + _b[L.g]*`gm' + _b[L2.g]*`g0' + _b[L.ts]*`tsm' + _b[L2.ts]*`ts0' if q == `e' + 1
    quietly replace fright = _b[_cons] + _b[L.g]*`g0' + _b[L2.g]*`gm' + _b[L.ts]*`ts0' + _b[L2.ts]*`tsm' if q == `e' + 1
}
quietly summarize ser if q == tq(2003q1)
scalar ser1 = r(mean)
foreach f in book right {
    gen double err`f' = g - f`f'
    quietly ttest err`f' = 0
    local suffix = cond("`f'" == "book", "_book", "")
    pnum sec14_8_poos`suffix' SER1 scalar(ser1) RMSFE r(sd_1) mean r(mu_1) t r(t)
}

* 14.4 and 14.9: monthly CRSP excess returns and the log dividend yield
import excel "$hk/Stock_Returns_1931_2002.xlsx", firstrow clear
gen m = ym(time, Month)
format m %tm
tsset m
regress ExReturn L.ExReturn if tin(1960m1, 2002m12), vce(robust)
hc0
pex sec14_4_ar1
regress ExReturn L.ExReturn L2.ExReturn if tin(1960m1, 2002m12), vce(robust)
hc0
pex sec14_4_ar2
regress ExReturn L(1/4).ExReturn if tin(1960m1, 2002m12), vce(robust)
hc0
pex sec14_4_ar4

* Dickey-Fuller regression with a drift on 1960:1-2002:12 (the first
* difference starts in 1960:2)
regress D.ln_DivYield L.ln_DivYield if tin(1960m2, 2002m12)
pex sec14_9_df
test _cons L.ln_DivYield
scalar phi1 = r(F)
dfuller ln_DivYield if tin(1960m2, 2002m12), lags(0)
pnum sec14_9_df_stats tau2 r(Zt) phi1 scalar(phi1)
regress ExReturn L.ExReturn LD.ln_DivYield if tin(1960m1, 2002m12), vce(robust)
hc0
pex sec14_9_adl1
regress ExReturn L.ExReturn L2.ExReturn LD.ln_DivYield L2D.ln_DivYield if tin(1960m1, 2002m12), vce(robust)
hc0
pex sec14_9_adl2
regress ExReturn L.ExReturn L.ln_DivYield if tin(1960m1, 2002m12), vce(robust)
hc0
pex sec14_9_adl3

* pseudo out-of-sample forecasts 1993:1-2002:12
gen double f3 = .
gen double f0 = .
forvalues e = `=tm(1992m12)'/`=tm(2002m11)' {
    quietly regress ExReturn L.ExReturn L.ln_DivYield if inrange(m, tm(1960m1), `e')
    quietly summarize ExReturn if m == `e'
    local r0 = r(mean)
    quietly summarize ln_DivYield if m == `e'
    quietly replace f3 = _b[_cons] + _b[L.ExReturn]*`r0' + _b[L.ln_DivYield]*r(mean) if m == `e' + 1
    quietly summarize ExReturn if inrange(m, tm(1960m1), `e')
    quietly replace f0 = r(mean) if m == `e' + 1
}
gen double e3 = ExReturn - f3
gen double e0 = ExReturn - f0
quietly summarize e3
scalar s3 = r(sd)
quietly summarize e0
scalar s0 = r(sd)
quietly summarize ExReturn if inrange(m, tm(1993m1), tm(2002m12))
pnum sec14_9_rmsfe adl3 scalar(s3) mean_only scalar(s0) zero r(sd)

* simulated data: the spurious regression and the AR(2) fitted by ML
import delimited "$hk/sim/ch14_rw.csv", asdouble clear
gen t = _n
tsset t
regress rw2 L.rw3
pex sec14_7_spurious
import delimited "$hk/sim/ch14_ar2.csv", asdouble case(preserve) clear
gen t = _n
tsset t
arima Y, ar(1/2)
pnum sec14_5_arima ar1 _b[ARMA:L.ar] ar2 _b[ARMA:L2.ar] mean _b[Y:_cons] sigma2 _b[sigma:_cons]^2

parity_close
