* Ruppert & Matteson, SDAFE 2e, Chapter 15 (ch15.do).
clear all
do sd_setup.do
parity_open ch15

capture program drop pjoh
program define pjoh
    * pjoh <id> <lags> <varlist>: eigenvalues, trace and max statistics of vecrank
    gettoken id 0 : 0
    gettoken K vars : 0
    quietly vecrank `vars', lags(`K') trend(constant) max
    matrix L = e(lambda)
    matrix T = e(trace)
    matrix M = e(max)
    local k : word count `vars'
    local out
    forvalues i = 1/`k' {
        local out `out' eig`i' `=L[1,`i']'
    }
    forvalues r = 0/`=`k'-1' {
        local out `out' trace`r' `=T[1,`r'+1]'
    }
    forvalues r = 0/`=`k'-1' {
        local out `out' max`r' `=M[1,`r'+1]'
    }
    pnum `id' `out'
end

import delimited using "$csv/treasury_yields.csv", clear asdouble case(preserve)
egen nm = rowmiss(v3mo v6mo v1yr v2yr v3yr)
keep if nm == 0
gen t = _n
tsset t
pjoh ex15_1_yields 2 v3mo v6mo v1yr v2yr v3yr
matrix list e(lambda)
matrix list e(trace)
matrix list e(max)

import delimited using "$csv/midcapD.csv", clear asdouble case(preserve)
foreach v in LSCC CSGS EC NYB ALTR APH CLS NET SBUX AYE {
    gen double p`v' = exp(sum(`v'))
}
gen t = _n
tsset t
pjoh ex15_2_midcap 2 pLSCC pCSGS pEC pNYB pALTR pAPH pCLS pNET pSBUX pAYE

import delimited using "$csv/mk_zero2.csv", clear asdouble case(preserve)
gen t = _n
tsset t
pjoh ex15_3_zero 2 M_1 M_2 M_3 M_4 M_5 M_6 M_7 M_8 M_9 M_10

import delimited using "$csv/CokePepsi.csv", clear asdouble case(preserve)
gen t = _n
tsset t
pjoh ex15_4_cokepepsi 2 KO_Adjusted PEP_Adjusted

import delimited using "$csv/Stock_FX_Bond.csv", clear asdouble case(preserve)
gen t = _n
tsset t
local s GM_AC F_AC UTX_AC CAT_AC MRK_AC PFE_AC IBM_AC MSFT_AC C_AC XOM_AC
pjoh ex15_5_stocks 2 `s'
pjoh ex15_5_stocks_k8 8 `s'

parity_close
