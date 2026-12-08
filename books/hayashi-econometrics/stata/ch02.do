* Hayashi, Econometrics, Chapter 2: Fama's test on Mishkin's data; Nerlove WLS (ch02.do).
clear all
do hy_setup.do
parity_open ch02

import delimited using "$csv/mishkin.csv", clear asdouble
gen t = _n
tsset t
gen double pai = ((cpi/L.cpi)^12 - 1)*100
gen double pai_approx = (cpi/L.cpi - 1)*1200
gen double rr = tbill_1 - pai
gen ym = year*100 + month

preserve
keep if ym >= 195301 & ym <= 197107
replace t = _n
tsset t
psum sec2_11_summ rr
pacq sec2_11_acf rr 12

* OLS with HC0: ivregress without endogenous regressors (large-sample robust variance)
ivregress 2sls pai tbill_1, vce(robust)
pex sec2_11_fama
test tbill_1 = 1
psc sec2_11_wald r(chi2)
ivregress 2sls pai_approx tbill_1, vce(robust)
pex sec2_11_vig

regress pai tbill_1
pex sec2_11_fama_ols
estat bgodfrey, lags(1)
psc ex2_1_bg1 el(r(chi2),1,1)
estat bgodfrey, lags(12)
psc ex2_1_bg12 el(r(chi2),1,1)
estat imtest, white
psc ex2_1_white r(chi2_h)
restore

keep if ym >= 195301 & ym <= 199012
ivregress 2sls pai tbill_1, vce(robust)
pex ex2_1_long
test tbill_1 = 1
psc ex2_1_long_wald r(chi2)

* Exercise 2: Nerlove
import delimited using "$csv/nerlove.csv", clear asdouble
gen double lq = ln(output)
gen double lqsq = lq^2
gen double ltc_pf = ln(total_cost/price_fuel)
gen double lpl_pf = ln(price_labor/price_fuel)
gen double lpk_pf = ln(price_capital/price_fuel)
gen double invq = 1/output
regress ltc_pf lq lqsq lpl_pf lpk_pf, vce(robust)
pex ex2_2_robust
regress ltc_pf lq lqsq lpl_pf lpk_pf
estat imtest, white
psc ex2_2_white r(chi2_h)
predict double e, resid
gen double e2 = e^2
regress e2 invq
pex ex2_2_var
predict double s2hat, xb
gen double w = 1/s2hat
regress ltc_pf lq lqsq lpl_pf lpk_pf [aw = w]
pex ex2_2_wls

parity_close
