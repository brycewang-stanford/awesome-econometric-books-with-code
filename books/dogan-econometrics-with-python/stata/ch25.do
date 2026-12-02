* Doğan and Taşpınar, Introduction to Econometrics with Python, Chapter 25:
* time series regression and forecasting (ch25.do). Reference run for
* ch25_time_series.py. The simulation draws are written by the Python
* script into $dg/sim (run it first).
clear all
set maxvar 10000
do dg_setup.do
parity_open ch25

* arima's default convergence criterion stops about 1e-4 (relative) short of
* the maximum of the likelihood; Newton-Raphson with tight tolerances reaches
* it (vce(opg) keeps the default standard errors, which technique(nr) would
* otherwise switch to OIM).
global tight technique(nr) nrtolerance(1e-12) tolerance(1e-14) ltolerance(1e-14) iterate(1000) vce(opg)

* ARIMA estimates in e(b) order: regressors, _cons, AR terms, sigma (as "sig").
capture program drop parima
program define parima
    args id
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colnames `b'
    local eqs : coleq `b'
    local k = colsof(`b')
    forvalues j = 1/`k' {
        local nm : word `j' of `names'
        local e : word `j' of `eqs'
        if "`e'" == "sigma" local nm sig
        else if "`e'" == "ARMA" local nm = subinstr("`nm'", ".", "_", .)
        file write pfile "`id',`nm'," %21.0g (`b'[1,`j']) "," %21.0g (sqrt(`V'[`j',`j'])) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end

* R2, adjusted R2, AIC and BIC of the last regression.
capture program drop pfit
program define pfit
    args id
    quietly estat ic
    tempname S
    matrix `S' = r(S)
    file write pfile "`id',r2," %21.0g (e(r2)) ",0" _n
    file write pfile "`id',r2a," %21.0g (e(r2_a)) ",0" _n
    file write pfile "`id',aic," %21.0g (`S'[1,5]) ",0" _n
    file write pfile "`id',bic," %21.0g (`S'[1,6]) ",0" _n
end

* ------------------------------------------------------------------ data
import excel "$dg/GrowthRate.xlsx", firstrow clear
gen t = tq(1960q1) + _n - 1
format t %tq
tsset t
tempfile growth
save `growth'

import delimited "$dg/TermSpread.csv", asdouble case(preserve) clear
gen t = tq(1960q1) + _n - 1
format t %tq
keep t RSPREAD
merge 1:1 t using `growth', nogenerate
tsset t
tempfile gs
save `gs'

import delimited "$dg/macroseries.csv", asdouble case(preserve) clear
gen t = tq(1957q1) + _n - 1
format t %tq
tsset t
gen double Inf = 400*(ln(cpi) - ln(L.cpi))
gen double Inf_lag1 = L.Inf
gen double Delta_Inf = Inf - Inf_lag1
forvalues j = 1/4 {
    gen double L`j'_Delta_Inf = L`j'.Delta_Inf
    gen double L`j'_u_rate = L`j'.u_rate
}
tempfile macro
save `macro'

* ------------------------------------------- Tables 25.1 and 25.2
use `growth', clear
gen double GDP = exp(Y)
gen double AnnualRate = 400*D.Y
local first = tq(2016q1) - tq(1960q1) + 1
forvalues j = 1/8 {
    local i = `first' + `j' - 1
    pnum sec25_1_gdp gdp`j' GDP[`i']
}
forvalues j = 1/8 {
    local i = `first' + `j' - 1
    pnum sec25_1_gdp rate`j' AnnualRate[`i']
}

use `macro', clear
forvalues j = 1/5 {
    local i = _N - 5 + `j'
    pnum sec25_2_inf inf`j' Inf[`i']
}
forvalues j = 1/5 {
    local i = _N - 5 + `j'
    pnum sec25_2_inf dinf`j' Delta_Inf[`i']
}

* ------------------------------------------------- autocorrelations
use `growth', clear
corrgram YGROWTH, lags(12)
forvalues j = 1/12 {
    pnum sec25_3_acf ac`j' el(r(AC),1,`j')
}
corrgram D.YGROWTH, lags(12)
forvalues j = 1/12 {
    pnum sec25_3_acf_diff ac`j' el(r(AC),1,`j')
}

* ------------------------------------- Table 25.3: AR(1) and AR(2)
* The sample is cut first, then the lags are formed.
use `growth', clear
keep if tin(1962q1, 2017q3)
tsset t
regress YGROWTH L.YGROWTH
pex sec25_4_ar1
pfit sec25_4_ar1_fit
regress YGROWTH L.YGROWTH L2.YGROWTH
pex sec25_4_ar2
pfit sec25_4_ar2_fit
regress YGROWTH L.YGROWTH L2.YGROWTH, robust
pex sec25_4_ar2_hc1

* exact maximum likelihood
arima YGROWTH, ar(1) $tight
parima sec25_5_arima1
quietly estat ic
matrix S = r(S)
pnum sec25_5_arima1_ic ll e(ll) aic S[1,5] bic S[1,6]
arima YGROWTH, ar(1/2) $tight
parima sec25_5_arima2
quietly estat ic
matrix S = r(S)
pnum sec25_5_arima2_ic ll e(ll) aic S[1,5] bic S[1,6]

* Table 25.4: ten quarters ahead from the AR(2) on 1960:Q1-2017:Q4
use `growth', clear
arima YGROWTH, ar(1/2) $tight
tsappend, add(10)
predict double f, y dynamic(tq(2018q1))
predict double mse, mse dynamic(tq(2018q1))
gen double lo = f - invnormal(0.975)*sqrt(mse)
gen double hi = f + invnormal(0.975)*sqrt(mse)
foreach v in f lo hi {
    forvalues j = 1/10 {
        local i = 232 + `j'
        pnum sec25_6_forecast `v'`j' `v'[`i']
    }
}

* ----------------------- Table 25.5: AR(1), AR(4) of the change in inflation
* The lags are formed on the whole series, then the sample is cut.
use `macro', clear
keep if tin(1962q1, 2004q4)
regress Delta_Inf L1_Delta_Inf, robust
pex sec25_7_ar1
pfit sec25_7_ar1_fit
regress Delta_Inf L1_Delta_Inf L2_Delta_Inf L3_Delta_Inf L4_Delta_Inf, robust
pex sec25_7_ar4
pfit sec25_7_ar4_fit
test L2_Delta_Inf L3_Delta_Inf L4_Delta_Inf
psc sec25_7_ar4_F r(F)

* -------------------------------------- Table 25.6: ADL(2,1), ADL(2,2)
use `gs', clear
keep if tin(1962q1, 2017q3)
tsset t
gen double Ylag1 = L.YGROWTH
gen double Ylag2 = L2.YGROWTH
gen double RSpread_lag1 = L.RSPREAD
gen double RSpread_lag2 = L2.RSPREAD
regress YGROWTH Ylag1 Ylag2 RSpread_lag1, robust
pex sec25_8_adl21
pfit sec25_8_adl21_fit
regress YGROWTH Ylag1 Ylag2 RSpread_lag1 RSpread_lag2, robust
pex sec25_8_adl22
pfit sec25_8_adl22_fit
test RSpread_lag1 RSpread_lag2
psc sec25_8_adl22_F r(F)

* regressions with AR(2) errors
arima YGROWTH RSpread_lag1 if tin(1962q3, 2017q3), ar(1/2) $tight
parima sec25_9_arimax21
arima YGROWTH RSpread_lag1 RSpread_lag2 if tin(1962q4, 2017q3), ar(1/2) $tight
parima sec25_9_arimax22

* -------------- Table 25.8: RMSFE of AR(2) and ADL(2,2), POOS 2007:Q1-2017:Q3
regress YGROWTH Ylag1 Ylag2
scalar ser_ar = e(rmse)
scalar fpe_ar = sqrt((e(N) + 2 + 1)/e(N))*e(rmse)
regress YGROWTH Ylag1 Ylag2 RSpread_lag1 RSpread_lag2
scalar ser_adl = e(rmse)
scalar fpe_adl = sqrt((e(N) + 4 + 1)/e(N))*e(rmse)
scalar ss_ar = 0
scalar ss_adl = 0
scalar nf = 0
forvalues q = `=tq(2007q1)'/`=tq(2017q3)' {
    quietly {
        regress YGROWTH Ylag1 Ylag2 if t < `q'
        predict double fh if t == `q', xb
        summarize fh, meanonly
        scalar fa = r(mean)
        drop fh
        regress YGROWTH Ylag1 Ylag2 RSpread_lag1 RSpread_lag2 if t < `q'
        predict double fh if t == `q', xb
        summarize fh, meanonly
        scalar fd = r(mean)
        drop fh
        summarize YGROWTH if t == `q', meanonly
        scalar ss_ar = ss_ar + (r(mean) - fa)^2
        scalar ss_adl = ss_adl + (r(mean) - fd)^2
        scalar nf = nf + 1
    }
}
pnum sec25_12_rmsfe RMSFE_POOS_ar sqrt(ss_ar/nf) RMSFE_POOS_adl sqrt(ss_adl/nf)
pnum sec25_12_rmsfe RMSFE_SER_ar ser_ar RMSFE_SER_adl ser_adl RMSFE_FPE_ar fpe_ar RMSFE_FPE_adl fpe_adl

* --------------------- Table 25.7: Phillips curve and ADL(4,4) of inflation
use `macro', clear
keep if tin(1962q1, 2004q4)
regress Delta_Inf L1_u_rate
pex sec25_10_phillips
regress Delta_Inf L1_Delta_Inf L2_Delta_Inf L3_Delta_Inf L4_Delta_Inf L1_u_rate L2_u_rate L3_u_rate L4_u_rate, robust
pex sec25_10_adl44
pfit sec25_10_adl44_fit
test L1_u_rate L2_u_rate L3_u_rate L4_u_rate
psc sec25_10_adl44_F r(F)

* ---------- Table 25.9: RMSFE of the ADL(4,4), POOS 1990:Q1-2004:Q4
* book: the coefficient on lag j of the unemployment rate times lag j + 1
regress Delta_Inf L1_Delta_Inf L2_Delta_Inf L3_Delta_Inf L4_Delta_Inf L1_u_rate L2_u_rate L3_u_rate L4_u_rate
scalar ser44 = e(rmse)
scalar fpe44 = sqrt((e(N) + 8 + 1)/e(N))*e(rmse)
scalar ss_b = 0
scalar ss_c = 0
scalar nf = 0
forvalues q = `=tq(1990q1)'/`=tq(2004q4)' {
    quietly {
        regress Delta_Inf L1_Delta_Inf L2_Delta_Inf L3_Delta_Inf L4_Delta_Inf L1_u_rate L2_u_rate L3_u_rate L4_u_rate if t < `q'
        gen double fb = _b[_cons] + _b[L1_Delta_Inf]*L1_Delta_Inf + _b[L2_Delta_Inf]*L2_Delta_Inf ///
            + _b[L3_Delta_Inf]*L3_Delta_Inf + _b[L4_Delta_Inf]*L4_Delta_Inf ///
            + _b[L1_u_rate]*L.L1_u_rate + _b[L2_u_rate]*L2.L1_u_rate ///
            + _b[L3_u_rate]*L3.L1_u_rate + _b[L4_u_rate]*L4.L1_u_rate if t == `q'
        predict double fc if t == `q', xb
        gen double eb = (Delta_Inf - fb)^2
        gen double ec = (Delta_Inf - fc)^2
        summarize eb, meanonly
        scalar ss_b = ss_b + r(sum)
        summarize ec, meanonly
        scalar ss_c = ss_c + r(sum)
        scalar nf = nf + 1
        drop fb fc eb ec
    }
}
pnum sec25_13_rmsfe poos_book sqrt(ss_b/nf) poos_correct sqrt(ss_c/nf) ser ser44 fpe fpe44

* ------------------------------------------------- lag order selection
* AR(p) without a constant, p = 0..8, exact ML on all observations.
capture program drop icsel
program define icsel
    args id y
    tempname A B
    matrix `A' = J(1, 9, .)
    matrix `B' = J(1, 9, .)
    quietly count if !missing(`y')
    local n = r(N)
    tempvar y2
    quietly gen double `y2' = `y'^2
    quietly summarize `y2', meanonly
    local ll0 = -`n'/2*(ln(2*_pi*r(sum)/`n') + 1)
    matrix `A'[1, 1] = -2*`ll0' + 2
    matrix `B'[1, 1] = -2*`ll0' + ln(`n')
    forvalues p = 1/8 {
        quietly arima `y', ar(1/`p') noconstant $tight
        quietly estat ic
        matrix `A'[1, `p' + 1] = el(r(S), 1, 5)
        matrix `B'[1, `p' + 1] = el(r(S), 1, 6)
    }
    forvalues p = 0/8 {
        file write pfile "`id',aic`p'," %21.0g (`A'[1, `p' + 1]) ",0" _n
    }
    forvalues p = 0/8 {
        file write pfile "`id',bic`p'," %21.0g (`B'[1, `p' + 1]) ",0" _n
    }
    * selected orders (first minimum)
    foreach m in A B {
        local best 0
        forvalues p = 1/8 {
            if ``m''[1, `p' + 1] < ``m''[1, `best' + 1] local best `p'
        }
        c_local sel`m' `best'
    }
end
use `growth', clear
keep if tin(1962q1, 2017q3)
icsel sec25_11_ic_growth YGROWTH
local g_aic `selA'
local g_bic `selB'
use `macro', clear
keep if tin(1962q1, 2004q4)
icsel sec25_11_ic_inflation Delta_Inf
pnum sec25_11_order growth_aic `g_aic' growth_bic `g_bic' inflation_aic `selA' inflation_bic `selB'

* -------------------------- Tables 25.10, 25.11: OLS with stochastic trends
* The draws are the book's (seed 42), written by ch25_time_series.py.
foreach n in 100 500 1000 {
    use "$dg/sim/ch25_ar1_n`n'.dta", clear
    scalar sb = 0
    scalar st = 0
    quietly forvalues r = 1/1000 {
        gen double y = sum(e`r')
        gen double yl = cond(_n == 1, 0, y[_n-1])
        regress y yl
        scalar sb = sb + _b[yl]
        scalar st = st + _b[yl]/_se[yl]
        drop y yl
    }
    pnum sec25_14_ar1_n`n' b sb/1000 t st/1000

    use "$dg/sim/ch25_spur_n`n'.dta", clear
    scalar sb = 0
    scalar st = 0
    quietly forvalues r = 1/1000 {
        gen double y1 = sum(a`r') + 0.2*(_n - 1)
        gen double y2 = sum(b`r') + 0.5*(_n - 1)
        regress y1 y2
        scalar sb = sb + _b[y2]
        scalar st = st + _b[y2]/_se[y2]
        drop y1 y2
    }
    pnum sec25_14_spur_n`n' b sb/1000 t st/1000
}

* ---------------- Table 25.12: Dickey-Fuller critical values by simulation
* Up to one lagged difference, chosen by AIC on the common sample (obs 3-100),
* then dfuller on every observation the chosen order allows.
use "$dg/sim/ch25_adf.dta", clear
gen tt = _n
tsset tt
matrix ST = J(1000, 2, .)
local col 0
foreach k in c ct {
    local ++col
    local tr = cond("`k'" == "ct", "tt", "")
    local trend = cond("`k'" == "ct", "trend", "")
    quietly forvalues r = 1/1000 {
        gen double y = sum(`k'`r')
        regress D.y L.y `tr' if tt >= 3
        local a0 = -2*e(ll) + 2*e(rank)
        regress D.y L.y LD.y `tr' if tt >= 3
        local a1 = -2*e(ll) + 2*e(rank)
        local p = cond(`a1' < `a0', 1, 0)
        dfuller y, lags(`p') `trend'
        matrix ST[`r', `col'] = r(Zt)
        drop y
    }
}
clear
svmat double ST
* NumPy's percentile: linear interpolation between order statistics
capture program drop npct
program define npct, rclass
    args v p
    quietly {
        preserve
        keep `v'
        sort `v'
        local h = (_N - 1)*`p'/100
        local lo = floor(`h') + 1
        local fr = `h' - floor(`h')
        return scalar q = `v'[`lo'] + `fr'*(`v'[`lo' + 1] - `v'[`lo'])
        restore
    }
end
foreach v in ST1 ST2 {
    foreach p in 1 5 10 {
        npct `v' `p'
        local `v'_`p' = r(q)
    }
    summarize `v', meanonly
    local `v'_m = r(mean)
}
pnum sec25_15_adfcrit c1 `ST1_1' c5 `ST1_5' c10 `ST1_10' ct1 `ST2_1' ct5 `ST2_5' ct10 `ST2_10' c_mean `ST1_m' ct_mean `ST2_m'

* ------------------------------ ADF tests: log GDP (trend) and inflation
* lags 0..4 chosen by AIC on the common sample, then dfuller.
capture program drop adfaic
program define adfaic
    args id y trend
    tempvar tr obs
    quietly gen `tr' = _n
    quietly gen `obs' = _n
    local tv = cond("`trend'" == "trend", "`tr'", "")
    local best 0
    local bestaic .
    forvalues p = 0/4 {
        local dl = cond(`p' > 0, "L(1/`p')D.`y'", "")
        quietly regress D.`y' L.`y' `dl' `tv' if `obs' >= 6
        local a = -2*e(ll) + 2*e(rank)
        if `a' < `bestaic' {
            local bestaic `a'
            local best `p'
        }
    }
    dfuller `y', lags(`best') `trend'
    pnum `id' stat r(Zt) lags `best' N r(N) p r(p)
end
use `growth', clear
adfaic sec25_16_adf_gdp Y trend
use `macro', clear
keep if tin(1962q1, 2004q4)
tsset t
adfaic sec25_16_adf_inf Inf

* ------------------------------------------------- QLR tests for a break
* ADL(2,2) of GDP growth, 1962:Q1-2017:Q4 (lags formed inside), HC1,
* breaks 1970:Q1-2005:Q4; D = 1 after the break date.
use `gs', clear
keep if tin(1962q1, 2017q4)
tsset t
gen double Ylag1 = L.YGROWTH
gen double Ylag2 = L2.YGROWTH
gen double RSpread_lag1 = L.RSPREAD
gen double RSpread_lag2 = L2.RSPREAD
tempfile gs2
save `gs2'
scalar best = -1
local j 0
quietly forvalues tau = `=tq(1970q1)'/`=tq(2005q4)' {
    local ++j
    gen D = t > `tau'
    gen double DR1 = D*RSpread_lag1
    gen double DR2 = D*RSpread_lag2
    regress YGROWTH Ylag1 Ylag2 RSpread_lag1 RSpread_lag2 D DR1 DR2, robust
    test D DR1 DR2
    file write pfile "sec25_17_qlr_gdp_path,F`j'," %21.0g (r(F)) ",0" _n
    if r(F) > best {
        scalar best = r(F)
        scalar bdate = `tau' - tq(1960q1)
    }
    drop D DR1 DR2
}
pnum sec25_17_qlr_gdp qlr best date bdate
psc sec25_17_qlr_gdp_sb best

* ADL(4,4) of the change in inflation, breaks 1970:Q1-1997:Q4, Newey-West
* with 4 lags and no N/(N-K) factor (statsmodels' HAC): newey, then hc0.ado.
use `macro', clear
keep if tin(1962q1, 2004q4)
tsset t
scalar best = -1
local j 0
quietly forvalues tau = `=tq(1970q1)'/`=tq(1997q4)' {
    local ++j
    gen D = t > `tau'
    forvalues k = 1/4 {
        gen double DU`k' = D*L`k'_u_rate
    }
    newey Delta_Inf L1_Delta_Inf L2_Delta_Inf L3_Delta_Inf L4_Delta_Inf L1_u_rate L2_u_rate L3_u_rate L4_u_rate D DU1 DU2 DU3 DU4, lag(4)
    hc0
    test D DU1 DU2 DU3 DU4
    file write pfile "sec25_17_qlr_inf_path,F`j'," %21.0g (r(F)) ",0" _n
    if r(F) > best {
        scalar best = r(F)
        scalar bdate = `tau' - tq(1960q1)
    }
    drop D DU1 DU2 DU3 DU4
}
pnum sec25_17_qlr_inf qlr best date bdate

* -------------- Table 25.13: POOS after the break, 2003:Q1-2017:Q4, from 1981:Q1
use `gs2', clear
keep if t >= tq(1981q1)
regress YGROWTH Ylag1 Ylag2 RSpread_lag1 RSpread_lag2
scalar ser_b = e(rmse)
scalar fpe_b = sqrt((e(N) + 2 + 1)/e(N))*e(rmse)
regress YGROWTH Ylag1 Ylag2 RSpread_lag1 RSpread_lag2 if t <= tq(2002q4)
scalar ser_t = e(rmse)
scalar fpe_t = sqrt((e(N) + 4 + 1)/e(N))*e(rmse)
scalar ss = 0
scalar se1 = 0
scalar nf = 0
forvalues q = `=tq(2003q1)'/`=tq(2017q4)' {
    quietly {
        regress YGROWTH Ylag1 Ylag2 RSpread_lag1 RSpread_lag2 if t < `q'
        predict double fh if t == `q', xb
        gen double e = YGROWTH - fh
        summarize e, meanonly
        scalar ss = ss + r(sum)^2
        scalar se1 = se1 + r(sum)
        scalar nf = nf + 1
        drop fh e
    }
}
pnum sec25_18_rmsfe poos sqrt(ss/nf) ser_book ser_b fpe_book fpe_b ser_text ser_t fpe_text fpe_t mean_error se1/nf

parity_close
