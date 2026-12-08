* Hamilton, Time Series Analysis, Chapter 20 (RcompHam94 p647.R): Johansen.
clear all
do ham_setup.do
parity_open ch20

hamm ppp
keep if inrange(m, tm(1973m2), tm(1989m10))
gen double p = 100*ln(PZUNEW/PZUNEW[1])
gen double ner = -100*ln(EXRITL/EXRITL[1])
gen double pstar = 100*ln(PC6IT/PC6IT[1])

vecrank p ner pstar, lags(12) trend(constant) max
matrix L = e(lambda)
matrix M = e(max)
matrix Tr = e(trace)
forvalues j = 1/3 {
    file write pfile "ex20_647_eig,lambda`j'," %21.0g (L[1,`j']) ",0" _n
}
forvalues j = 1/3 {
    file write pfile "ex20_647_max,max`=`j'-1'," %21.0g (M[1,`j']) ",0" _n
}
forvalues j = 1/3 {
    file write pfile "ex20_647_trace,trace`=`j'-1'," %21.0g (Tr[1,`j']) ",0" _n
}
psc ex20_647_T e(N)

vec p ner pstar, lags(12) rank(1)
matrix B = e(beta)
local llu = e(ll)
pnum ex20_647_beta ner B[1,2] pstar B[1,3] ll e(ll)

constraint define 1 [_ce1]p = 1
constraint define 2 [_ce1]ner = 0
vec p ner pstar, lags(12) rank(1) bconstraints(1 2)
psc ex20_647_lr_ner e(chi2_res)
matrix B = e(beta)
psc ex20_647_lr_ner_beta B[1,3]

* beta = (1,-1,-1)' known: VAR in differences with the known error-correction term
gen double ec = p - ner - pstar
var D.p D.ner D.pstar, lags(1/11) exog(L.ec)
psc ex20_647_lr_ppp 2*(`llu' - e(ll))

parity_close
