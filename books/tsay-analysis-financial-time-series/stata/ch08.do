* Tsay, Analysis of Financial Time Series, 3rd ed., Chapter 8 (ch08.do).
clear all
do af_setup.do
parity_open ch08

* Example 8.4: VAR of the monthly IBM and S&P 500 log returns (percent)
import delimited using "$csv/m-ibmsp2608.csv", clear asdouble
gen double ibm2 = 100 * ln(1 + ibm)
gen double sp2 = 100 * ln(1 + sp)
drop ibm sp
rename (ibm2 sp2) (ibm sp)
gen t = _n
tsset t
varsoc ibm sp, maxlag(6)
pvarsoc ex8_4_varsoc
var ibm sp, lags(1/5)
pvar ex8_4_var ibm sp

* Example 8.6: log 1-year and 3-year rates
import delimited using "$csv/m-gs1n3-5301.csv", clear asdouble
gen double r1 = ln(gs1)
gen double r3 = ln(gs3)
gen t = _n
tsset t
varsoc r1 r3, maxlag(8)
pvarsoc ex8_6_varsoc
var r1 r3, lags(1/4)
pvar ex8_6_var r1 r3

* 8.6 cointegration of the weekly 3-month and 6-month T-bill rates
import delimited using "$csv/w-tb3n6ms.csv", clear asdouble
rename (v3m v6m) (tb3 tb6)
gen t = _n
tsset t
vecrank tb3 tb6, lags(3) max
pvecrank sec8_6_tb_cajo 2
vec tb3 tb6, lags(3) rank(1)
pvar sec8_6_tb_vec D_tb3 D_tb6
pbeta sec8_6_tb_vec_beta

* 8.8 pairs trading
import delimited using "$csv/d-vale0206.csv", clear asdouble
gen double vale = ln(adjclose)
gen t = _n
keep t vale
tempfile v
save `v'
import delimited using "$csv/d-bhp0206.csv", clear asdouble
gen double bhp = ln(adjclose)
gen t = _n
keep t bhp
merge 1:1 t using `v', nogenerate
tsset t
regress bhp vale
pex sec8_8_pairs
predict double spread, residuals
dfuller spread, lags(1)
psc sec8_8_spread_adf r(Zt)

parity_close
