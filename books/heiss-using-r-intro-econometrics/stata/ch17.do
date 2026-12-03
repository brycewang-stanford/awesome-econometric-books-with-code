* Heiss and Brunner, Using R for Introductory Econometrics, Chapter 17 --
* Stata reference run (ch17.do).
clear all
do hr_setup.do
parity_open ch17

* ---- binary responses (mroz); two extra rows for the predictions of Example 17.1.2
use "$hd/mroz.dta", clear
local N0 = _N
set obs `=_N + 2'
local r1 = `N0' + 1
local r2 = `N0' + 2
replace nwifeinc = 100 in `r1'
replace nwifeinc = 0 in `r2'
replace educ = 5 in `r1'
replace educ = 17 in `r2'
replace exper = 0 in `r1'
replace exper = 30 in `r2'
replace age = 20 in `r1'
replace age = 52 in `r2'
replace kidslt6 = 2 in `r1'
replace kidslt6 = 0 in `r2'
replace kidsge6 = 0 in `r1'/`r2'
generate byte newrow = _n > `N0'
generate double ex_sq = exper^2
local x nwifeinc educ exper ex_sq age kidslt6 kidsge6

regress inlf `x', vce(hc3)
pex ex17_1_1
predict double p_lin, xb
pnum ex17_1_2 pr1 p_lin[`r1'] pr2 p_lin[`r2']
pnum ex17_1_6_lin pr1 p_lin[`r1'] pr2 p_lin[`r2']
pex ex17_1_7_lin

logit inlf `x'
pex ex17_1_3
pnum ex17_1_3_fit llf e(ll) prsquared e(r2_p)
predict double p_logit, pr
pnum ex17_1_6_logit pr1 p_logit[`r1'] pr2 p_logit[`r2']
predict double xb_logit, xb
generate double d_logit = exp(xb_logit)/(1 + exp(xb_logit))^2 if !newrow
summarize d_logit, meanonly
pbscale ex17_1_7_logit_manual r(mean)
* Example 17.1.8: average partial effects, expersq a variable of its own
margins, dydx(*)
quietly margins, dydx(*) post
pex ex17_1_8

probit inlf `x'
pex ex17_1_4
pnum ex17_1_4_fit llf e(ll) prsquared e(r2_p)
pnum ex17_1_5_llr llr e(chi2) pval e(p)
scalar ll_full = e(ll)
predict double p_probit, pr
pnum ex17_1_6_probit pr1 p_probit[`r1'] pr2 p_probit[`r2']
predict double xb_probit, xb
generate double d_probit = normalden(xb_probit) if !newrow
summarize d_probit, meanonly
pbscale ex17_1_7_probit_manual r(mean)
* the book's restricted model is a logit
logit inlf nwifeinc educ kidslt6 kidsge6 if !newrow
scalar lr2 = 2*(ll_full - e(ll))
pnum ex17_1_5_lr llr lr2 pval chi2tail(3,lr2)

* ---- Tobit (Example 17.2) and its partial effects on E(y) at the means
drop if newrow
tobit hours `x', ll(0)
pex ex17_2
pterm ex17_2_sigma sigma sqrt(_b[/var(e.hours)]) _se[/var(e.hours)]/(2*sqrt(_b[/var(e.hours)]))
margins, dydx(*) predict(ystar(0,.)) atmeans post
pex ex17_2_margeff

* ---- Heckit (Example 17.5)
heckman lwage educ exper ex_sq, select(inlf = educ exper ex_sq nwifeinc age kidslt6 kidsge6) twostep
pex ex17_5_heckman, eq(lwage)
pterm ex17_5_heckman_lambda lambda _b[/mills:lambda] _se[/mills:lambda]

* ---- counts (Example 17.3)
use "$hd/crime1.dta", clear
local x pcnv avgsen tottime ptime86 qemp86 inc86 black hispan born60
regress narr86 `x'
pex ex17_3_lin
poisson narr86 `x'
pex ex17_3_poisson
glm narr86 `x', family(poisson) scale(x2)
pex ex17_3_qpoisson

* ---- censored regression (Example 17.4)
use "$hd/recid.dta", clear
generate double ln_durat = log(durat)
generate double ub = cond(cens != 0, ., ln_durat)
intreg ln_durat ub workprg priors tserved felon alcohol drugs black married educ age
pex ex17_4
pterm ex17_4_sigma sigma exp(_b[/lnsigma]) exp(_b[/lnsigma])*_se[/lnsigma]

parity_close
