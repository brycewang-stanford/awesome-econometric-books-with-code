* Tsay, Multivariate Time Series Analysis with R and Financial Applications,
* Chapter 1 -- the data of Figures 1.1-1.3 (rcommands_ch1.txt).
clear all
do mts_setup.do
parity_open ch01

import delimited using "$csv/q-gdpunemp.csv", clear asdouble
gen t = _n
tsset t
gen double lgdp = ln(gdp)
gen double dlgdp = D.lgdp
gen double drate = D.rate
quietly summarize dlgdp
pnum ex1_1_diff mean_lgdp r(mean) std_lgdp r(sd) N r(N)
quietly summarize drate
pnum ex1_1_diff mean_rate r(mean) std_rate r(sd)
quietly correlate dlgdp drate
pnum ex1_1_diff corr r(rho)

parity_close
