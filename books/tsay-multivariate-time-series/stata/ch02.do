* Tsay, Multivariate Time Series Analysis with R and Financial Applications,
* Chapter 2 -- stationary VAR models (rcommands_ch2.txt).
clear all
do mts_setup.do
parity_open ch02
capture erase ch02_irf.irf

import delimited using "$csv/q-gdp-ukcaus.csv", clear asdouble
foreach v in uk ca us {
    gen double l`v' = ln(`v')
}
gen t = _n
tsset t
foreach v in uk ca us {
    replace `v' = 100*D.l`v'
}
drop in 1
replace t = _n
tsset t

* 2.3 VAR(2): the book's least-squares divisor, then Stata's default
var uk ca us, lags(1/2) dfk
pvar ex2_3_ls uk ca us
var uk ca us, lags(1/2)
pvar ex2_3_var uk ca us
matrix S = e(Sigma)
local T = e(N)
local lnd = ln(e(detsig_ml))
pnum ex2_3_stats sig_uk_uk S[1,1] sig_uk_ca S[1,2] sig_uk_us S[1,3] sig_ca_ca S[2,2] sig_ca_us S[2,3] sig_us_us S[3,3]
pnum ex2_3_stats detsig e(detsig_ml) mts_aic `lnd'+2*2*9/`T' mts_bic `lnd'+2*9*ln(`T')/`T' mts_hq `lnd'+2*2*9*ln(ln(`T'))/`T'
pnum ex2_3_stats ll e(ll) aic e(aic) sbic e(sbic) hqic e(hqic)

* 2.10 forecasts (with parameter uncertainty)
fcast compute f_, step(8)
forvalues h = 1/8 {
    foreach e in uk ca us {
        pnum ex2_10_fcast `e'_`h' f_`e'[125+`h']
        pnum ex2_10_fcast_se `e'_`h' f_`e'_se[125+`h']
    }
}
drop f_*

* 2.11-2.12 impulse responses and FEVD of the unrestricted VAR(2)
irf create var2, set(ch02_irf) step(12)
pirf ch02_irf.irf var2 ex2_11 ex2_12_fevd 6

* 2.5 order selection on z/100 (common sample of 112 quarters)
foreach v in uk ca us {
    gen double `v'1 = `v'/100
}
varsoc uk1 ca1 us1, maxlag(13)
pvarsoc ex2_5_varsoc
pmtsorder sec2_5_mts 3 125

parity_close
capture erase ch02_irf.irf
