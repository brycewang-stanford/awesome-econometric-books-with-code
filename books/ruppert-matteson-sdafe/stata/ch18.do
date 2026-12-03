* Ruppert & Matteson, SDAFE 2e, Chapter 18 (ch18.do).
clear all
do sd_setup.do
parity_open ch18

capture program drop peig
program define peig
    * peig <id> <varlist>: eigenvalues of the covariance matrix (pca, covariance)
    gettoken id vars : 0
    quietly pca `vars', covariance
    matrix E = e(Ev)
    local out
    forvalues i = 1/`=colsof(E)' {
        local out `out' ev`i' `=E[1,`i']'
    }
    pnum `id' `out'
end

import delimited using "$csv/treasury_yields.csv", clear asdouble case(preserve)
local ys v1mo v3mo v6mo v1yr v2yr v3yr v5yr v7yr v10yr v20yr v30yr
local ds
foreach v of local ys {
    gen double d`v' = `v' - `v'[_n-1]
    local ds `ds' d`v'
}
peig ex18_1_yields `ds'

import delimited using "$csv/equityFunds.csv", clear asdouble case(preserve)
local eq EASTEU LATAM CHINA INDIA ENERGY MINING GOLD WATER
peig ex18_2_equity `eq'
quietly factor `eq', ml factors(4) protect(50) seed(1)
matrix P = e(Psi)
local out
forvalues i = 1/8 {
    local out `out' psi_`: word `i' of `eq'' `=P[1,`i']'
}
pnum ex18_5_fa `out'

import delimited using "$csv/DowJones30.csv", clear asdouble case(preserve)
peig ex18_3_dow AA AXP T BA CAT C KO DD EK XOM GE GM HWP HD HON INTC IBM IP JPM JNJ MCD MRK MSFT MMM MO PG SBC UTX WMT DIS

import delimited using "$csv/CRSPmon.csv", clear asdouble case(preserve)
gen t = _n
save "`c(tmpdir)'/sd_crspmon.dta", replace
import delimited using "$csv/FamaFrench_mon_69_98.csv", clear asdouble case(preserve)
gen t = _n
merge 1:1 t using "`c(tmpdir)'/sd_crspmon.dta", nogenerate
foreach k in ge ibm mobil {
    replace `k' = 100*`k' - RF
    quietly regress `k' Mkt_RF SMB HML
    pex ex18_4_`k'
    predict double e_`k', residuals
    matrix b_`k' = e(b)
}
quietly correlate e_ge e_ibm e_mobil
matrix R = r(C)
pnum ex18_4_rescor ge_ibm R[2,1] ge_mobil R[3,1] ibm_mobil R[3,2]
mata:
    B = st_matrix("b_ge")[1..3] \ st_matrix("b_ibm")[1..3] \ st_matrix("b_mobil")[1..3]
    F = st_data(., ("Mkt_RF", "SMB", "HML"))
    E = st_data(., ("e_ge", "e_ibm", "e_mobil"))
    n = rows(F)
    C = B*variance(F)*B' + diag(diagonal(variance(E))*(n-1)/(n-4))
    st_matrix("C", C)
end
pmat ex18_4_cov cov C ge ibm mobil

parity_close
