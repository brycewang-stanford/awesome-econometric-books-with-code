* Heiss and Brunner, Using Python for Introductory Econometrics, Chapter 15 --
* Stata reference run (ch15.do).
clear all
do hp_setup.do
parity_open ch15

use "$hd/mroz.dta", clear
drop if missing(lwage)
generate double ln_wage = log(wage)
generate double ex_sq = exper^2
quietly regress ln_wage educ
scalar b_ols = _b[educ]
quietly ivregress 2sls ln_wage (educ = fatheduc), small
scalar b_iv = _b[educ]
pnum ex15_1_manual b_ols b_ols b_iv b_iv
regress ln_wage educ
pex ex15_1_ols
ivregress 2sls ln_wage (educ = fatheduc), small
pex ex15_1_iv

regress educ exper ex_sq motheduc fatheduc
pex ex15_5_redf
predict double educ_fitted, xb
predict double v, residuals
regress ln_wage educ_fitted exper ex_sq
pex ex15_5_secstg
ivregress 2sls ln_wage (educ = motheduc fatheduc) exper ex_sq, small
pex ex15_5_iv
pex ex15_8_iv
predict double u_iv, residuals
regress ln_wage v educ exper ex_sq
pex ex15_7
regress u_iv exper ex_sq motheduc fatheduc
pnum ex15_8_sargan r2 e(r2) n e(N) teststat e(N)*e(r2) pval chi2tail(1,e(N)*e(r2))

use "$hd/card.dta", clear
generate double ln_wage = log(wage)
generate double ex_sq = exper^2
local ctrl exper ex_sq black smsa south smsa66 reg662 reg663 reg664 reg665 reg666 reg667 reg668 reg669
regress educ nearc4 `ctrl'
pex ex15_4_redf
regress ln_wage educ `ctrl'
pex ex15_4_ols
ivregress 2sls ln_wage (educ = nearc4) `ctrl', small
pex ex15_4_iv

use "$hd/jtrain.dta", clear
drop if missing(lscrap)
keep if inlist(year, 1987, 1988)
xtset fcode year
generate double d_lscrap = D.lscrap
generate double d_hrsemp = D.hrsemp
generate double d_grant = D.grant
ivregress 2sls d_lscrap (d_hrsemp = d_grant), small
pex ex15_10

parity_close
