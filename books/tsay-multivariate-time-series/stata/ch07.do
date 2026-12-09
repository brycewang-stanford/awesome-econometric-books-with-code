* Tsay, Multivariate Time Series Analysis with R and Financial Applications,
* Chapter 7 -- the multivariate ARCH tests of MarchTest, the VAR(1) of the decile
* returns and the univariate GARCH(1,1) step of dccPre (rcommands_ch7.txt).
* The multivariate volatility models themselves have no StatsPAI counterpart.
clear all
do mts_setup.do
parity_open ch07

* 7.1 MarchTest on the IBM and S&P log returns
import delimited using "$csv/m-ibmsp-6111.csv", clear asdouble
replace ibm = ln(ibm+1)
replace sp = ln(sp+1)
gen t = _n
tsset t
pmarch ex7_1_march_ibmsp 10 ibm sp
* the other three MarchTest statistics, on the demeaned returns (at = scale(rtn, scale=F))
foreach v in ibm sp {
    quietly summarize `v'
    replace `v' = `v' - r(mean)
}
pmq ex7_1_march4_ibmsp 10 0 ibm sp, march

* 7.2 VAR(1) of the decile log returns (the book's divisor: dfk) and the
* test on its residuals
import delimited using "$csv/m-dec125910-6111.csv", clear asdouble
foreach v in dec1 dec2 dec5 {
    replace `v' = ln(`v'+1)
}
gen t = _n
tsset t
var dec1 dec2 dec5, lags(1) dfk
pvar ex7_2_var1 dec1 dec2 dec5
foreach v in dec1 dec2 dec5 {
    predict double a_`v', residuals equation(`v')
}
pmarch ex7_2_march 10 a_dec1 a_dec2 a_dec5
pmq ex7_2_march4 10 0 a_dec1 a_dec2 a_dec5, march

* 7.6 dccPre(rtn, include.mean=T, p=0): demean, then GARCH(1,1) without a mean
import delimited using "$csv/m-ibmspko-6111.csv", clear asdouble
gen t = _n
tsset t
foreach v in ibm sp ko {
    replace `v' = ln(`v'+1)
    quietly summarize `v'
    replace `v' = `v' - r(mean)
    arch `v', noconstant arch(1) garch(1) $tight
    parch ex7_6_dccpre_`v'
}

parity_close
