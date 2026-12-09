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
* tseries::po.test (demeaned): residuals z of v1yr on the others with a constant;
* alpha from z_t on z_(t-1) without a constant, k its residuals, n = N - 1,
* l = trunc(n/100), s2 = sum(k^2)/n, s2l = s2 + (2/n) sum_{i<=l} (1 - i/(l+1)) sum_t k_t k_(t-i),
* Zalpha = n (alpha - 1) - n^2 (s2l - s2) / (2 sum z_(t-1)^2)
quietly regress v1yr v3mo v6mo v2yr v3yr
local npo = e(N)
local bpo b_cons `=_b[_cons]'
foreach v in v3mo v6mo v2yr v3yr {
    local bpo `bpo' b_`v' `=_b[`v']'
}
predict double zpo, residuals
quietly regress zpo L.zpo, noconstant
local apo = _b[L.zpo]
predict double kpo if e(sample), residuals
gen double z1sq = L.zpo^2
gen byte inpo = e(sample)
mata:
    k = st_data(., "kpo", "inpo")
    z1 = st_data(., "z1sq", "inpo")
    n = rows(k)
    l = trunc(n/100)
    s2 = sum(k:^2)/n
    acc = 0
    for (i = 1; i <= l; i++) acc = acc + (1 - i/(l+1)) * sum(k[(i+1)..n] :* k[1..(n-i)])
    s2l = s2 + 2*acc/n
    a = strtoreal(st_local("apo"))
    st_numscalar("zpo_stat", n*(a - 1) - 0.5*n^2*(s2l - s2)/sum(z1))
    st_numscalar("zpo_l", l)
end
pnum ex15_1_po Zalpha scalar(zpo_stat) lags scalar(zpo_l) n_series `npo' `bpo'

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
