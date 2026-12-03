* Heiss and Brunner, Using Python for Introductory Econometrics, Chapter 8 --
* Stata reference run (ch08.do). HC0 = vce(robust) rescaled by (n - k)/n (hc0.ado).
clear all
do hp_setup.do
parity_open ch08

use "$hd/gpa3.dta", clear
keep if spring == 1
local x sat hsperc tothrs female black white
regress cumgpa `x'
pex ex8_2
test black white
psc ex8_2_f_default r(F)
psc ex8_2_p_default r(p)
regress cumgpa `x', vce(robust)
hc0
pex ex8_2_hc0
test black white
psc ex8_2_f_hc0 r(F)
psc ex8_2_p_hc0 r(p)
regress cumgpa `x', vce(hc3)
pex ex8_2_hc3
test black white
psc ex8_2_f_hc3 r(F)
psc ex8_2_p_hc3 r(p)

use "$hd/hprice1.dta", clear
regress price lotsize sqrft bdrms
pex ex8_4
estat hettest, rhs iid
psc ex8_4_bp_lm r(chi2)
psc ex8_4_bp_lm_pval r(p)
estat hettest, rhs fstat
psc ex8_4_bp_f r(F)
psc ex8_4_bp_f_pval r(p)
predict double u, residuals
generate double resid_sq = u^2
regress resid_sq lotsize sqrft bdrms
pex ex8_4_aux

generate double ln_price = log(price)
generate double ln_lotsize = log(lotsize)
generate double ln_sqrft = log(sqrft)
regress ln_price ln_lotsize ln_sqrft bdrms
pex ex8_5
estat hettest, rhs iid
psc ex8_5_bp r(chi2)
psc ex8_5_bp_pval r(p)
predict double yhat, xb
predict double u5, residuals
generate double u52 = u5^2
generate double yhat2 = yhat^2
regress u52 yhat yhat2
local W = e(N)*e(r2)
psc ex8_5_white `W'
psc ex8_5_white_pval chi2tail(2,`W')

use "$hd/401ksubs.dta", clear
keep if fsize == 1
generate double agesq25 = (age-25)^2
regress nettfa inc agesq25 male e401k, vce(robust)
hc0
pex ex8_6_ols
regress nettfa inc agesq25 male e401k [aw = 1/inc]
pex ex8_6_wls
pex sec8_1_wls_default
regress nettfa inc agesq25 male e401k [aw = 1/inc], vce(hc3)
pex sec8_1_wls_hc3

use "$hd/smoke.dta", clear
generate double ln_income = log(income)
generate double ln_cigpric = log(cigpric)
generate double agesq_d = age^2
local x ln_income ln_cigpric educ age agesq_d restaurn
regress cigs `x'
pex ex8_7_ols
estat hettest, rhs iid
psc ex8_7_bp r(chi2)
psc ex8_7_bp_pval r(p)
predict double u, residuals
generate double logu2 = log(u^2)
regress logu2 `x'
pex ex8_7_fgls_aux
predict double g, xb
generate double w = 1/exp(g)
regress cigs `x' [aw = w]
pex ex8_7_wls

parity_close
