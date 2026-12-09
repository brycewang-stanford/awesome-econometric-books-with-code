* Cameron, Analysis of Economics Data (2022)
* Chapter 5 -- bivariate data summary (aed_ch05.do).
clear all
do aed_setup.do
parity_open ch05

* --- 5.1 Tables 5.1 and 5.2
use "$dd/AED_HOUSE.DTA", clear
psumm sec5_1_summ price size bedrooms bathrooms lotsize age monthsold list
foreach v in price size {
    summarize `v', detail
    pnum sec5_1_`v' N r(N) mean r(mean) sd r(sd) var r(Var) skewness r(skewness) kurtosis r(kurtosis)
    pnum sec5_1_`v' p1 r(p1) p5 r(p5) p10 r(p10) p25 r(p25) p50 r(p50) p75 r(p75) p90 r(p90)
    pnum sec5_1_`v' p95 r(p95) p99 r(p99) sum r(sum) min r(min) max r(max)
}
mean price
pmean sec5_1_meanprice
mean size
pmean sec5_1_meansize

* --- 5.2 two-way tabulation (Tables 5.3, 5.4)
generate pricerange = price
recode pricerange (1/249999=1) (250000/400000=2)
generate sizerange = size
recode sizerange (1/1799=1) (1800/2399=2) (2400/4000=3)
tabulate pricerange sizerange, row expected chi2 matcell(F)
pnum sec5_2_chi2 chi2 r(chi2)
* counts row by row, empty cells skipped
matrix v = vec(F')'
pmat sec5_2_tab v

* --- 5.4 covariance and correlation
correlate price size, covariance
pnum sec5_4_cov var_price r(Var_1) cov r(cov_12) var_size r(Var_2)
correlate price size
pnum sec5_4_cov corr r(rho)

* --- 5.5-5.7 regression (Table 5.5)
regress price size
pex sec5_5_reg
pfit sec5_5_fit
regress price
pex sec5_5_mean

* --- 5.8 prediction
regress price size
pnum sec5_8_pred2000 yhat _b[_cons]+_b[size]*2000
predict double yhat
* the book's do-file has "generate double resid = y - yhat"; there is no y
generate double resid = price - yhat
psumm sec5_8_summ price yhat
quietly summarize resid
pnum sec5_8_resid sd r(sd) min r(min) max r(max)

* --- 5.10 reverse regression
regress size price
pex sec5_10_reverse

* --- 5.11 five observations
clear
input x y
 1 1
 2 2
 3 2
 4 2
 5 3
end
regress y x
pex sec5_11_reg
pfit sec5_11_fit
correlate y x
pnum sec5_11_r corr r(rho)

* --- 5.12 local linear regression, bandwidth 300, at the 29 sizes
use "$dd/AED_HOUSE.DTA", clear
sort size
lpoly price size, degree(1) bwidth(300) at(size) generate(ylpoly) nograph
* at size 3300 only one house is in the window: ylpoly is missing (skipped)
forvalues j = 1/`=_N' {
    if !missing(ylpoly[`j']) pnum sec5_12_lpoly v`j' ylpoly[`j']
}
* lowess with the default bandwidth 0.8, at each house in order of size.
* Within tied sizes the fit depends on the row order: sort by price too.
sort size price
lowess price size, generate(ylowess) nograph
forvalues j = 1/`=_N' {
    pnum sec5_12_lowess v`j' ylowess[`j']
}

parity_close
