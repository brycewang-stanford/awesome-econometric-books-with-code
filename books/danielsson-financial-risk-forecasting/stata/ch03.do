* Daníelsson, Financial Risk Forecasting, Chapter 3 (ch03.do).
clear all
do frf_setup.do
parity_open ch03

* Listing 3.3: EWMA correlations of stocks A and B (demeaned returns)
import delimited using "$csv/stocks.csv", clear asdouble
foreach v in a b {
    gen double r`v' = ln(`v') - ln(`v'[_n-1])
}
drop in 1
gen t = _n
tsset t
foreach v in a b {
    quietly summarize r`v'
    replace r`v' = r`v' - r(mean)
}
mata:
Y = st_data(., ("ra", "rb"))
S = variance(Y)
TT = rows(Y)
rho = J(TT, 1, .)
rho[1] = S[1,2]/sqrt(S[1,1]*S[2,2])
for (i = 2; i <= TT; i++) {
    S = 0.94*S + (1-0.94)*Y[i-1,]'*Y[i-1,]
    rho[i] = S[1,2]/sqrt(S[1,1]*S[2,2])
}
st_matrix("H", rho[1::6]')
st_matrix("L", rho[TT-5::TT]')
end
forvalues j = 1/6 {
    pnum ex3_3_ewma_head r`j' H[1,`j']
}
forvalues j = 1/6 {
    pnum ex3_3_ewma_tail r`j' L[1,`j']
}

* Listing 3.7, DCC: no StatsPAI counterpart. Stata's mgarch dcc (ra rb = ,
* noconstant), arch(1) garch(1) stops with "initial values not feasible" on
* these returns (also in percent), so it is not run here.

parity_close
