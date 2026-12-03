* Hanck, Arnold, Gerber and Schmelzer, Introduction to Econometrics with R,
* Chapter 16 -- additional topics in time series regression (ch16.do).
* sandwich() is HC0 (hc0.ado); ur.df(..., selectlags = "AIC") compares 1-6
* lagged differences on the sample of the largest model and keeps it, so
* those tests are explicit regressions.
clear all
do hk_setup.do
parity_open ch16

import excel "$hk/us_macro_quarterly.xlsx", firstrow clear
rename A Date
gen q = yq(real(substr(Date, 1, 4)), real(substr(Date, 6, 2)))
format q %tq
tsset q
gen double g = 400*ln(GDPC96/L.GDPC96)
gen double ts = GS10 - TB3MS

* 16.1 the VAR(2) equations by OLS with HC0, Granger-causality tests
regress g L(1/2).g L(1/2).ts if tin(1981q1, 2012q4), vce(robust)
hc0
pex sec16_1_eq1
test L.ts L2.ts
psc sec16_1_granger_ts r(F)
regress ts L(1/2).g L(1/2).ts if tin(1981q1, 2012q4), vce(robust)
hc0
pex sec16_1_eq2
test L.g L2.g
psc sec16_1_granger_g r(F)

var g ts if tin(1981q1, 2012q4), lags(1/2)
local args
foreach e in g ts {
    foreach l in 1 2 {
        foreach v in g ts {
            local args `args' `e'_L`l'_`v' _b[`e':L`l'.`v']
        }
    }
    local args `args' `e'__cons _b[`e':_cons]
}
pnum sec16_1_var `args'
pnum sec16_1_adjr2 adjr2_g 1-(1-e(r2_1))*(e(N)-1)/(e(N)-5) adjr2_ts 1-(1-e(r2_2))*(e(N)-1)/(e(N)-5)
fcast compute f_, step(10)
local args
foreach v in g ts {
    forvalues h = 1/10 {
        quietly summarize f_`v' if q == tq(2012q4) + `h'
        local args `args' `v'_h`h' `=r(mean)'
    }
}
pnum sec16_1_iterated `args'

* direct two-quarter-ahead forecasts for 2013:Q2: the book's pairing of
* lags and values, and the one with 2012:Q4 on the second lag
foreach v in g ts {
    quietly summarize `v' if q == tq(2012q3)
    scalar `v'3 = r(mean)
    quietly summarize `v' if q == tq(2012q4)
    scalar `v'4 = r(mean)
}
regress g L2.g L3.g L2.ts L3.ts if tin(1981q1, 2012q4)
pex sec16_1_direct_eq1
scalar gb = _b[_cons] + _b[L2.g]*g3 + _b[L3.g]*g4 + _b[L2.ts]*ts3 + _b[L3.ts]*ts4
scalar gr = _b[_cons] + _b[L2.g]*g4 + _b[L3.g]*g3 + _b[L2.ts]*ts4 + _b[L3.ts]*ts3
regress ts L2.g L3.g L2.ts L3.ts if tin(1981q1, 2012q4)
pex sec16_1_direct_eq2
scalar tb = _b[_cons] + _b[L2.g]*g3 + _b[L3.g]*g4 + _b[L2.ts]*ts3 + _b[L3.ts]*ts4
scalar tr = _b[_cons] + _b[L2.g]*g4 + _b[L3.g]*g3 + _b[L2.ts]*ts4 + _b[L3.ts]*ts3
pnum sec16_1_direct g_book scalar(gb) g scalar(gr) ts_book scalar(tb) ts scalar(tr)

* 16.2 DF-GLS for log GDP 1962-2012, trend, two lagged differences
gen double lgdp = ln(GDPC96) if tin(1962q1, 2012q4)
dfgls lgdp, maxlag(2) trend
matrix R = r(results)
forvalues i = 1/`=rowsof(R)' {
    if R[`i', 1] == 2 scalar dfg = R[`i', colnumb(R, "DFGLS")]
}
psc sec16_2_dfgls scalar(dfg)

* 16.3 the interest rates 1962-2012: ADF (1-6 lags by AIC on a common
* sample, which starts in 1963:Q4) and DF-GLS (6 lags)
gen double w_TB3MS = TB3MS if tin(1962q1, 2012q4)
gen double w_TB10YS = GS10 if tin(1962q1, 2012q4)
gen double w_TSpread = w_TB10YS - w_TB3MS
capture program drop adfaic
program define adfaic, rclass
    args x nocons
    scalar best = .
    forvalues p = 1/6 {
        quietly regress D.`x' L.`x' L(1/`p')D.`x' if q >= tq(1963q4), `nocons'
        scalar aic = -2*e(ll) + 2*e(rank)
        if aic < scalar(best) {
            scalar best = aic
            local pbest = `p'
        }
    }
    regress D.`x' L.`x' L(1/`pbest')D.`x' if q >= tq(1963q4), `nocons'
    return scalar lags = `pbest'
end
foreach v in TB3MS TB10YS TSpread {
    adfaic w_`v'
    local p = r(lags)
    pex sec16_3_adf_`v'
    scalar tau = _b[L.w_`v']/_se[L.w_`v']
    test _cons L.w_`v'
    scalar phi1 = r(F)
    dfgls w_`v', maxlag(6) notrend
    matrix R = r(results)
    forvalues i = 1/`=rowsof(R)' {
        if R[`i', 1] == 6 scalar dfg = R[`i', colnumb(R, "DFGLS")]
    }
    pnum sec16_3_tests_`v' lags `p' tau2 scalar(tau) phi1 scalar(phi1) dfgls scalar(dfg)
}

* Engle-Granger: first stage, then ADF without deterministic terms
regress w_TB10YS w_TB3MS
pex sec16_3_eg_first
predict double zhat, residuals
adfaic zhat noconstant
local p = r(lags)
pex sec16_3_eg_adf
pnum sec16_3_eg_tau lags `p' tau _b[L.zhat]/_se[L.zhat]

* the VECM with Newey-West standard errors, automatic lag (adjust = T)
gen double dTB3 = D.w_TB3MS
gen double dTB10 = D.w_TB10YS
gen double dTB3_1 = L.dTB3
gen double dTB3_2 = L2.dTB3
gen double dTB10_1 = L.dTB10
gen double dTB10_2 = L2.dTB10
gen double ect1 = L.w_TSpread
foreach y in dTB10 dTB3 {
    regress `y' dTB3_1 dTB3_2 dTB10_1 dTB10_2 ect1
    nwbw
    newey `y' dTB3_1 dTB3_2 dTB10_1 dTB10_2 ect1, lag(`r(lag)')
    local k = cond("`y'" == "dTB10", 1, 2)
    pex sec16_3_vecm`k'
}

* 16.4 GARCH(1,1) for the daily percentage changes of the Wilshire 5000
import delimited "$hk/Wilshire5000.csv", clear
destring will5000indfc, replace force
drop if missing(will5000indfc)
gen t = _n
tsset t
gen double v = 100*(will5000indfc/L.will5000indfc - 1)
arch v, arch(1) garch(1) vce(oim)
pnum sec16_4_garch mu _b[v:_cons] omega _b[ARCH:_cons] alpha1 _b[ARCH:L.arch] beta1 _b[ARCH:L.garch]
pnum sec16_4_garch_se mu _se[v:_cons] omega _se[ARCH:_cons] alpha1 _se[ARCH:L.arch] beta1 _se[ARCH:L.garch]

parity_close
