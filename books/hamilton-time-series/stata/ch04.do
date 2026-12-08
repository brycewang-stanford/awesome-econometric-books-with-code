* Hamilton, Time Series Analysis, Chapter 4 (RcompHam94 p112.R): sample ACF and PACF.
clear all
do ham_setup.do
parity_open ch04

import delimited using "$csv/gnp1996.csv", clear asdouble case(preserve)
gen q = qofd(mdy(month, day, year))
format q %tq
tsset q
keep if inrange(q, tq(1947q1), tq(1988q4))
gen double y = ln(GNPH) - ln(L.GNPH)
drop in 1
tsset q

quietly corrgram y, lags(20)
matrix A = r(AC)
forvalues k = 1/20 {
    file write pfile "ex4_112_acf,ac`k'," %21.0g (A[1,`k']) ",0" _n
}
quietly pac y, yw lags(20) generate(pk) nograph
forvalues k = 1/20 {
    file write pfile "ex4_112_pacf,pac`k'," %21.0g (pk[`k']) ",0" _n
}

parity_close
