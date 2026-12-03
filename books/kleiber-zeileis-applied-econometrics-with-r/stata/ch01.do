* Kleiber and Zeileis, Chapter 1 -- introduction (ch01.do).
clear all
do kz_setup.do
parity_open ch01

kzload Journals
gen citeprice = price/citations
gen lsubs = log(subs)
gen lciteprice = log(citeprice)
regress lsubs lciteprice
pex sec1_1_journals

kzload CPS1985
gen lwage = log(wage)
gen exper2 = experience^2
regress lwage experience exper2 education
pex sec1_1_cps_lm
* prediction grid: experience min..max at mean education
quietly summarize education
local medu = r(mean)
quietly summarize experience
local emin = r(min)
local emax = r(max)
local N0 = _N
local ng = `emax' - `emin' + 1
set obs `= `N0' + `ng''
gen grid = _n > `N0'
replace experience = `emin' + _n - `N0' - 1 if grid
replace exper2 = experience^2 if grid
replace education = `medu' if grid
regress lwage experience exper2 education if !grid
predict yhat if grid, xb
predict sf if grid, stdf
forvalues i = 1/`ng' {
    local r = `N0' + `i'
    local e = experience[`r']
    file write pfile "sec1_1_pred_lm,x`e'," %21.0g (yhat[`r']) "," %21.0g (sf[`r']) _n
}
foreach q in 20 35 50 65 80 {
    qreg lwage experience exper2 education if !grid, quantile(0.`q')
    pex sec1_1_rq`q'
    predict q`q' if grid, xb
}
foreach q in 20 35 50 65 80 {
    forvalues i = 1/`ng' {
        local r = `N0' + `i'
        local e = experience[`r']
        file write pfile "sec1_1_pred_rq,q`q'_x`e'," %21.0g (q`q'[`r']) ",0" _n
    }
}
parity_close
