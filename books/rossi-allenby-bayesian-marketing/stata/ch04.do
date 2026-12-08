* Bayesian Statistics and Marketing, Chapter 4 (Scotch) -- Stata reference
* run: brand shares and the 21 marginal probits that anchor rmvpGibbs.
* Run python bsm_data.py first (CSV copies).
clear all
do bsm_setup.do
parity_open ch04

import delimited using "$csv/Scotch.csv", clear asdouble case(preserve)
* 4.1 purchase frequency of each brand
foreach v of varlist _all {
    quietly summarize `v', meanonly
    file write pfile "ex4_1_means,`v'," %21.0g (r(mean)) ",0" _n
}
* 4.2 intercept-only probit for each brand
foreach v of varlist _all {
    quietly probit `v'
    file write pfile "ex4_2_marg,`v'," %21.0g (_b[_cons]) "," %21.0g (_se[_cons]) _n
}
file write pfile "ex4_2_marg,_N," %21.0g (_N) "," _n
parity_close
