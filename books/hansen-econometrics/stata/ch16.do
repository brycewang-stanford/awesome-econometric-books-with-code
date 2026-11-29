* Hansen, Econometrics, Chapter 16: non-stationary time series -- Stata
* reference run of chapter16.do. Needs kpss (ssc install kpss).
clear all
do hansen_setup.do
parity_open ch16

capture program drop arseries
program define arseries
    * arseries <tag> <var> <maxp> <start> <dflags> <kpsslags> [notime]
    args tag y maxp start dflags klags notime
    forvalues p = 1/`maxp' {
        local trend time
        if "`notime'" != "" & `p' == 1 local trend
        quietly reg `y' L(1/`p').`y' `trend' if time >= `start'
        quietly estat ic
        matrix S = r(S)
        psc sec16_1_`tag'_aic`p' S[1,5]
    }
    dfuller `y', lags(`dflags') trend regress
    psc sec16_13_`tag'_Zt r(Zt)
    matrix T = r(table)
    file write pfile "sec16_13_`tag'_rho,L1," %21.0g (T[1,1]) "," %21.0g (T[2,1]) _n
    kpss `y', maxlag(`klags')
    psc sec16_15_`tag'_kpss r(kpss`klags')
    psc sec16_15_`tag'_kpss0 r(kpss0)
end

use "$h/FRED-QD", clear
tsset time
gen Y1 = ln(gdpc1)
gen Y2 = ln(pcndx)
arseries y1 Y1 8 tq(1961q1) 2 18
arseries y2 Y2 8 tq(1961q1) 3 18

use "$h/FRED-MD", clear
tsset time
gen Y3 = ln(excausx)
arseries y3 Y3 12 tm(1961m1) 10 26
gen Y4 = gs10
arseries y4 Y4 12 tm(1961m1) 11 26
gen Y5 = ln(oilpricex)
arseries y5 Y5 12 tm(1961m1) 1 26
gen Y6 = unrate
arseries y6 Y6 12 tm(1961m1) 6 26 notime
gen Y7 = ln(cpiaucsl)
arseries y7 Y7 12 tm(1961m1) 11 26
gen Y8 = ln(sp500)
arseries y8 Y8 12 tm(1961m1) 6 26

use "$h/FRED-QD", clear
tsset time
gen Y9 = civpart
arseries y9 Y9 8 tq(1961q1) 0 18

gen spread = gs10 - tb3ms
dfuller spread, lags(7) regress
psc sec16_23_spread_Zt r(Zt)
kpss spread, maxlag(18)
psc sec16_23_spread_kpss r(kpss18)
reg tb3ms gs10
pex sec16_23_eg_reg
predict double u, residual
dfuller u, lags(7) regress
psc sec16_23_eg_Zt r(Zt)

varsoc tb3ms gs10, maxlag(8)
fsoc sec16_24_soc
vec tb3ms gs10, lags(4) trend(rconstant)
pnz sec16_24_vec
matrix B = e(beta)
psc sec16_24_beta_gs10 B[1,2]
psc sec16_24_beta_cons B[1,3]
psc sec16_24_ll e(ll)
vecrank tb3ms gs10, lags(4) trend(rconstant)
matrix T = e(trace)
psc sec16_24_trace0 T[1,1]
psc sec16_24_trace1 T[1,2]
vecrank tb3ms tb6ms gs1 gs5 gs10, lags(4) trend(rconstant)
matrix T = e(trace)
forvalues r = 1/5 {
    psc sec16_25_trace`=`r'-1' T[1,`r']
}

parity_close
