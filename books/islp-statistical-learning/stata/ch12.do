* ISLP, lab of Chapter 12 (unsupervised learning) -- Stata reference run
* (ch12.do): the principal components of USArrests.
clear all
do isl_setup.do
parity_open ch12

use "$isl/USArrests.dta", clear
local vars Murder Assault UrbanPop Rape
local args
foreach v of local vars {
    quietly summarize `v'
    local args `args' mean_`v' `r(mean)'
}
foreach v of local vars {
    quietly summarize `v'
    local args `args' var_`v' `r(Var)'
}
pnum sec12_5_1_moments `args'
pca `vars'
matrix L = e(L)
matrix Ev = e(Ev)
local args
forvalues i = 1/4 {
    local s = cond(L[1, `i'] < 0, -1, 1)
    forvalues k = 1/4 {
        local args `args' pc`i'_`: word `k' of `vars'' `=`s' * L[`k', `i']'
    }
}
pnum sec12_5_1_loadings `args'
local args
forvalues i = 1/4 {
    local args `args' var_pc`i' `=Ev[1, `i'] * _N / (_N - 1)'
}
forvalues i = 1/4 {
    local args `args' ratio_pc`i' `=Ev[1, `i'] / 4'
}
pnum sec12_5_1_variance `args'

parity_close
