* Principles of Econometrics (5th ed.), Chapter 4: prediction, goodness of
* fit and modeling issues -- Stata reference run of chap04.do (Adkins and Hill).
clear all
do poe_setup.do
parity_open ch04

* Example 4.1  Prediction interval for food expenditure at income = 20
use "$poe/food", clear
quietly regress food_exp income
margins, at(income = 20)
pmg ex4_1_pred
margins, at(income = 20) predict(stdf) nose force
matrix marg = r(b)
psc ex4_1_sef marg[1,1]
* Example 4.2  R-squared as a squared correlation
predict yhat
correlate food_exp yhat
psc ex4_2_corr r(rho)
psc ex4_2_r2 e(r2)

* Example 4.3  Rescaling income
gen inc_dollar = income*100
reg food_exp income
pex ex4_3_m1
reg food_exp inc_dollar
pex ex4_3_m2

* Example 4.4  The linear-log food expenditure model
gen lincome = ln(income)
reg food_exp lincome
pex ex4_4
summarize income
scalar xbar = r(mean)
lincom lincome/xbar
plc ex4_4_me_xbar
foreach x in 10 20 30 {
    lincom lincome/`x'
    plc ex4_4_me_`x'
}

* Example 4.6  Jarque-Bera test of the residuals of the linear model
quietly reg food_exp income
predict ehat, resid
summarize ehat, detail
scalar jb = (r(N)/6)*((r(skewness)^2) + ((r(kurtosis)-3)^2)/4)
psc ex4_6_jb jb
psc ex4_6_p chi2tail(2, jb)
sktest ehat
psc ex4_6_sk_chi2 r(chi2)

* Example 4.7  Influential observations
quietly reg food_exp income
predict h, leverage
predict ehatstu, rstudent
predict ehatstd, rstandard
predict dfbeta2, dfbeta(income)
predict dfits, dfits
predict cooksd, cooksd
psum ex4_7 h ehatstu ehatstd dfbeta2 dfits cooksd

* Example 4.8  Wheat yield: linear and cubic trends
use "$poe/wa_wheat", clear
gen yield = greenough
reg yield time
pex ex4_8_lin
generate time0 = time/100
reg yield c.time0#c.time0#c.time0
pex ex4_8_cubic
margins, dydx(*) at(time0=(0.15 0.30 0.45))
pmg ex4_8_slope

* Example 4.9  A log-linear growth model
gen lyield = ln(yield)
reg lyield time
pex ex4_9
lincom 100*time
plc ex4_9_growth

* Examples 4.10-4.11  A log-linear wage equation and its predictions
use "$poe/cps5_small", clear
gen lwage = ln(wage)
reg lwage educ
pex ex4_10
predict ehat, residuals
summarize ehat, detail
scalar jb = (r(N)/6)*((r(skewness)^2) + ((r(kurtosis)-3)^2)/4)
psc ex4_10_jb jb
scalar sig2 = e(rmse)^2
margins, at(educ=12) expression(exp(xb()))
pmg ex4_11_natural
margins, at(educ=12) expression(exp(xb())*exp(sig2/2))
pmg ex4_11_corrected
predict lwagehat
gen yhatn = exp(lwagehat)
gen yhatc = yhatn*exp(sig2/2)
correlate wage yhatn
psc ex4_11_corr r(rho)
margins, at(educ=12)
matrix marg = r(b)
scalar hat = marg[1,1]
margins, at(educ=12) predict(stdf) nose force
matrix marg = r(b)
scalar stdf = marg[1,1]
scalar tc = invttail(e(df_r), .025)
psc ex4_11_lb exp(hat - tc*stdf)
psc ex4_11_ub exp(hat + tc*stdf)

* Example 4.12  A log-log poultry demand model
use "$poe/newbroiler", clear
gen lq = ln(q)
gen lp = ln(p)
reg lq lp
pex ex4_12
predict lqhat
gen qhatc = exp(lqhat)*exp(e(rmse)^2/2)
correlate q qhatc
psc ex4_12_corr r(rho)
parity_close
