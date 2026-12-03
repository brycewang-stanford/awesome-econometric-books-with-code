* Brooks, Chapter 17 -- unit-root tests (ch17.do)
clear all
do bf_setup.do
parity_open ch17
use "$bf/UKHP.dta", clear
rename average_house_price hp
gen double dhp = 100*(hp - hp[_n-1])/hp[_n-1]
gen double dhp1 = hp - hp[_n-1]
drop in 1/2
gen m = mofd(month)
tsset m, monthly
foreach v in hp dhp1 dhp {
    dfuller `v', lags(10)
    pnum sec17_1_adf_`v' Zt r(Zt) p r(p) N r(N)
}
dfgls hp, maxlag(10) notrend
matrix R = r(results)
psc sec17_2_dfgls_hp R[1,5]
parity_close
