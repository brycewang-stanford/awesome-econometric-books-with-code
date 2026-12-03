* Chernozhukov et al., Applied Causal Inference Powered by ML and AI --
* module T, regression discontinuity on Progresa (ch13.do).
clear all
do cml_setup.do
parity_open ch13

import delimited using "$cm/progresa.csv", clear asdouble
capture drop v1
destring _all, replace force
rename index pov_index
foreach v of varlist _all {
    quietly drop if missing(`v')
}
local covs hhpiso hhrooms hhwater hhwaterin hhbano hhownhouse hhsize hhelect headage ///
    heademp wifeage wifeeduc headeduc child_0to5 boy_0to5 conspcfood_t0 conspcnonfood_t0
foreach p in food_t1:conspcfood_t1 nonfood_t1:conspcnonfood_t1 food_t2:conspcfood_t2 nonfood_t2:conspcnonfood_t2 {
    tokenize `p', parse(":")
    rdrobust `3' pov_index, c(0) rho(1) masspoints(off)
    pest sec13_1_`1' e(tau_cl) e(se_tau_rb) h e(h_l)
    rdrobust `3' pov_index, c(0) rho(1) masspoints(off) covs(`covs')
    pest sec13_2_`1'_covs e(tau_cl) e(se_tau_rb) h e(h_l)
}

parity_close
