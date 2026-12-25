* Verbeek, A Guide to Modern Econometrics, Chapter 8 (ch08.do).
clear all
do vb_setup.do
parity_open ch08

capture program drop padf
program define padf
    * padf <id> <var> <options> : <lags>: dfuller t statistic at each number of lags
    gettoken id 0 : 0
    gettoken v 0 : 0
    gettoken opt 0 : 0, parse(":")
    gettoken colon lags : 0, parse(":")
    local out
    foreach k of numlist `lags' {
        quietly dfuller `v', `opt' lags(`k')
        local t`k' = r(Zt)
        local out `out' t`k' `t`k''
    }
    pnum `id' `out'
end

* Table 8.1 and Section 8.4: stock prices and the price/earnings ratio
use "$dta/pe.dta", clear
tsset year
generate double lnp = ln(price)
padf ex8_1 lnp trend : 0/6
dfuller logpe, lags(0)
psc ex8_4_logpe r(Zt)

* Tables 8.2-8.4: purchasing power parity, Italy and France
use "$dta/ppp.dta", clear
tsset time
padf ex8_2_it lnit trend : 0/12
padf ex8_2_fr lnfr trend : 0/12
padf ex8_3_c lnx "" : 0/6
padf ex8_3_ct lnx trend : 0/6
generate double rer = lnx - lnp
padf ex8_4_c rer "" : 0/6 12
padf ex8_4_ct rer trend : 0/6 12

* Table 8.5 and Section 8.9: interest rates, January 1970 - February 1991
use "$dta/irates.dta", clear
generate t = _n
keep if t >= 278
replace t = _n
tsset t
arima r1, ar(1) $tight
parima ex8_5
regress r3 r1
pex ex8_9_r3
regress r12 r1
pex ex8_9_r12
regress r60 r1
pex ex8_9_r60

* Tables 8.6-8.7: volatility of the $/DM exchange rate
use "$dta/garch.dta", clear
drop if missing(ddm)
generate double y = 100*ddm
generate t = _n
tsset t
arch y, arch(1/6) $tight
parch ex8_6_arch6
arch y, arch(1) garch(1) $tight
parch ex8_6_garch
arch y, arch(1) garch(1) distribution(t) $tight
parch ex8_7_garch_t
* EGARCH: BHHH then Newton-Raphson from the default starts; the second pass
* polishes with nrtolerance(1e-5) (1e-7 backs up for ever at this maximum)
arch y, earch(1) egarch(1) technique(bhhh 20 nr 200) difficult iterate(60) vce(oim)
matrix b0 = e(b)
tsfine arch y, earch(1) egarch(1) from(b0) technique(nr) nrtolerance(1e-5) tolerance(1e-12) iterate(100) vce(oim)
parch ex8_7_egarch

parity_close
