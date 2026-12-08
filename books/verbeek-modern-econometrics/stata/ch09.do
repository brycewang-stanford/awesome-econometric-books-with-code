* Verbeek, A Guide to Modern Econometrics, Chapter 9 (ch09.do).
clear all
do vb_setup.do
parity_open ch09

capture program drop padf
program define padf
    * padf <id> <var> <options> : <lags>: dfuller t statistic at each number of lags
    gettoken id 0 : 0
    gettoken v 0 : 0
    gettoken opt 0 : 0, parse(":")
    gettoken colon lags : 0, parse(":")
    local out
    foreach k of numlist `lags' {
        quietly dfuller `v', `opt' lags(`k')
        local t`k' = r(Zt)
        local out `out' t`k' `t`k''
    }
    pnum `id' `out'
end

capture program drop pjoh
program define pjoh
    * pjoh <id> <trace|max> <vars> , lags(K): eigenvalues and rank test statistics (vecrank)
    syntax anything, lags(integer)
    gettoken id anything : anything
    gettoken kind vars : anything
    quietly vecrank `vars', lags(`lags') trend(rconstant) max
    matrix L = e(lambda)
    matrix T = e(`kind')
    local k : word count `vars'
    local out
    forvalues j = 1/`k' {
        local l`j' = L[1,`j']
        local out `out' lambda`j' `l`j''
    }
    forvalues j = 0/`=`k'-1' {
        local s`j' = T[1,`j'+1]
        local out `out' stat`j' `s`j''
    }
    pnum `id' `out'
end

capture program drop pbeta
program define pbeta
    * pbeta <id> <vars> , lags(K): first cointegrating vector of a rank-1 VECM
    syntax anything, lags(integer)
    gettoken id vars : anything
    quietly vec `vars', rank(1) lags(`lags') trend(rconstant)
    matrix B = e(beta)
    local k = colsof(B)
    local names : colnames B
    local out
    forvalues j = 2/`k' {
        local nm : word `j' of `names'
        if "`nm'" == "_cons" local nm _cons
        local v`j' = B[1,`j']
        local out `out' `nm' `v`j''
    }
    pnum `id' `out'
end

* Section 9.2: spurious regression
use "$dta/spurious.dta", clear
regress y x
pex ex9_2

* Tables 9.1-9.5: purchasing power parity, Italy and France
use "$dta/ppp.dta", clear
tsset time
padf ex9_1_c lnp "" : 0/6 12 24 36
padf ex9_1_ct lnp trend : 0/6 12 24 36
regress lnx lnp
pex ex9_2_eg
predict double e2, residuals
padf ex9_2_adf e2 noconstant : 0/6
regress lnx lnit lnfr
pex ex9_3_eg
predict double e3, residuals
padf ex9_3_adf e3 noconstant : 0/6
pjoh ex9_4_k3 max lnx lnit lnfr, lags(3)
pjoh ex9_4_k13 max lnx lnit lnfr, lags(13)
pbeta ex9_5_beta lnx lnit lnfr, lags(13)

* Section 9.6, Tables 9.6-9.7: money demand
* the file's variable names are permuted; rename them by their contents
use "$dta/money.dta", clear
rename (m infl cpr y) (x_infl x_m x_y x_cpr)
rename (x_infl x_m x_y x_cpr) (infl m y cpr)
generate t = _n
tsset t
regress m y tbr
pex ex9_6_md
predict double emd, residuals
dfuller emd, lags(6)
psc ex9_6_md_adf r(Zt)
regress infl tbr
pex ex9_6_fe
predict double efe, residuals
dfuller efe, lags(6)
psc ex9_6_fe_adf r(Zt)
regress cpr tbr
pex ex9_6_rp
predict double erp, residuals
dfuller erp, lags(6)
psc ex9_6_rp_adf r(Zt)
pjoh ex9_6_trace5 trace m infl cpr y tbr, lags(5)
pjoh ex9_6_trace6 trace m infl cpr y tbr, lags(6)
pjoh ex9_6_max5 max m infl cpr y tbr, lags(5)
pjoh ex9_6_max6 max m infl cpr y tbr, lags(6)
pjoh ex9_7_md max m infl y tbr, lags(6)
pjoh ex9_7_rp max cpr infl y tbr, lags(6)
pbeta ex9_7_md_beta m infl y tbr, lags(6)
pbeta ex9_7_rp_beta cpr infl y tbr, lags(6)

parity_close
