* Pfaff, Chapter 7 (listings 7-1, 7-2): Engle-Granger two-step method,
* UK consumption, income and wealth, 1967q2-1991q2.
clear all
do pf_setup.do
parity_open ch07

import delimited using "$csv/Raotbl3.csv", clear asdouble
keep if obs >= 3
tsset obs

* 7.1 long-run regressions, residual ADF and Jarque-Bera
foreach eq in "lc li lw" "li lc lw" "lw li lc" {
    local y : word 1 of `eq'
    regress `eq'
    pex ex7_1_`y'
    predict double e_`y', residuals
    dfuller e_`y', noconstant lags(1)
    local tau = r(Zt)
    local n = r(N)
    quietly summarize e_`y', detail
    local jb = r(N)/6 * (r(skewness)^2 + (r(kurtosis)-3)^2/4)
    pnum ex7_1_`y'_tests tau `tau' jb `jb' N `n'
}
dfuller e_lc, noconstant lags(1)
psc ex7_1_eg r(Zt)

* 7.2 error-correction models
regress D.lc L.e_lc LD.lc LD.li LD.lw
pex ex7_2_ecm1
regress D.li L.e_li LD.lc LD.li LD.lw
pex ex7_2_ecm2

parity_close
