* Paccagnini, Macroeconometrics, Chapter 12 -- empircal_example_gar_final_portable.py
* (growth-at-risk quantile regressions with the NFCI)
clear all
do pa_setup.do
parity_open ch12

import delimited using "$pa/NFCI.csv", clear asdouble
generate q = qofd(date(observation_date, "YMD"))
collapse (mean) nfci, by(q)
tempfile nf
save `nf'
import delimited using "$pa/fred3.csv", clear asdouble
merge 1:1 q using `nf', keep(master match) nogenerate
tsset q, quarterly
generate double gdp_growth = 100*(ln(gdpc1) - ln(L4.gdpc1))
generate double inflation = 100*(ln(gdpdef) - ln(L4.gdpdef))
generate double gdp_forward = F4.gdp_growth
keep if inrange(q, tq(1971q1), tq(2024q3)) & !missing(gdp_growth, inflation, nfci, gdp_forward)
foreach x in gdp_growth inflation nfci gdp_forward {
    quietly summarize `x'
    pnum ex12_1_summ `x'_mean r(mean) `x'_std r(sd)
}
foreach t in 05 10 25 50 75 90 95 {
    qreg gdp_forward gdp_growth inflation nfci, quantile(0.`t')
    pex ex12_2_q`t'
    predict double g`t', xb
    quietly count if gdp_forward < g`t' - 1e-8
    pnum ex12_3_coverage below_`t' r(N)/_N
    pnum ex12_3_last gar_`t' g`t'[_N]
}
regress gdp_forward gdp_growth inflation nfci
pex ex12_2_ols
parity_close
