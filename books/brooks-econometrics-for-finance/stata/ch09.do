* Brooks, Chapter 9 -- principal components (ch09.do)
clear all
do bf_setup.do
parity_open ch09
use "$bf/fred.dta", clear
pca gs3 gs1 gs10 gs5 gs3m gs6m
matrix Ev = e(Ev)
matrix L = e(L)
local cum = 0
local tot = 0
forvalues j = 1/6 {
    local tot = `tot' + Ev[1,`j']
}
forvalues j = 1/6 {
    pnum sec9_1_eigen e`j' Ev[1,`j']
}
forvalues j = 1/6 {
    local cum = `cum' + Ev[1,`j']
    pnum sec9_1_eigen cum`j' `cum'/`tot'
}
* eigenvectors with their largest element positive
forvalues j = 1/6 {
    local big = 0
    forvalues i = 1/6 {
        if abs(L[`i',`j']) > abs(`big') local big = L[`i',`j']
    }
    local s = sign(`big')
    forvalues i = 1/6 {
        pnum sec9_1_loadings v`i'`j' `s'*L[`i',`j']
    }
}
parity_close
