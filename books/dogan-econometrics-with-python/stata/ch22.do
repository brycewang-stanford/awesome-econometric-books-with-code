* Doğan and Taşpınar, Chapter 22 -- instrumental variables regression (ch22.do).
* The book's IV fits use linearmodels' cov_type="robust" (HC0): ivregress 2sls, vce(robust).
clear all
do dg_setup.do
parity_open ch22
set type double

import excel using "$dg/cig_ch12.xlsx", firstrow clear
gen rprice = avgprs/cpi
gen salestax = (taxs - tax)/cpi
gen cigtax = tax/cpi
gen rincome = (income/pop)/cpi
psum sec22_1_summ rprice salestax cigtax rincome packpc

gen lpackpc = log(packpc)
gen lrprice = log(rprice)
gen lrincome = log(rincome)
preserve
keep if year == 1995
ivregress 2sls lpackpc (lrprice = salestax), vce(robust)
pex sec22_2_iv
ivregress 2sls lpackpc lrincome (lrprice = salestax), vce(robust)
pex sec22_3_iv_inc
ivregress 2sls lpackpc lrincome (lrprice = salestax cigtax), vce(robust)
pex sec22_4_iv_two
restore

* Ten-year differences 1985-1995
sort state year
foreach v in lpackpc lrprice lrincome salestax cigtax {
    by state: gen d_`v' = `v' - `v'[_n-1]
}
keep if year == 1995
rename (d_lpackpc d_lrprice d_lrincome d_salestax d_cigtax) (packdiff pricediff incomediff salestaxdiff cigtaxdiff)
local z1 salestaxdiff
local z2 cigtaxdiff
local z3 salestaxdiff cigtaxdiff
forvalues k = 1/3 {
    ivregress 2sls packdiff incomediff (pricediff = `z`k''), vce(robust)
    pex sec22_5_col`k'
}
forvalues k = 1/3 {
    regress pricediff `z`k'' incomediff, robust
    pex sec22_6_first`k'
    test `z`k''
    pnum sec22_6_first`k'_F F r(F) p r(p)
}
ivregress 2sls packdiff incomediff (pricediff = salestaxdiff cigtaxdiff), vce(robust)
predict e, resid
estat overid
local score = r(score)
local p_score = r(p_score)
regress e salestaxdiff cigtaxdiff incomediff
test salestaxdiff cigtaxdiff
pnum sec22_7_J J 2*r(F) p chi2tail(1,2*r(F))
ivregress 2sls packdiff incomediff (pricediff = salestaxdiff cigtaxdiff)
estat overid
pnum sec22_7_overid score `score' p_score `p_score' sargan r(sargan) p_sargan r(p_sargan) basmann r(basmann) p_basmann r(p_basmann)

* Acemoglu, Johnson and Robinson (2001)
use "$dg/maketable1.dta", clear
regress logpgp95 avexpr if baseco == 1 & !missing(logpgp95, avexpr)
pex sec22_8_fig_ols
regress avexpr logem4
pex sec22_10_first
test logem4
pnum sec22_10_first_F F r(F) p r(p)

use "$dg/maketable2.dta", clear
regress logpgp95 avexpr
pex sec22_9_ols1
regress logpgp95 avexpr lat_abst
pex sec22_9_ols2
regress logpgp95 avexpr lat_abst asia africa other
pex sec22_9_ols3

use "$dg/maketable4.dta", clear
keep if baseco == 1
ivregress 2sls logpgp95 (avexpr = logem4), vce(robust)
pex sec22_11_iv

parity_close
