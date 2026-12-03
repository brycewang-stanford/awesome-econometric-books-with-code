* Colonescu, Principles of Econometrics with R, Chapter 4 (ch04.do).
clear all
do rp_setup.do
parity_open ch04

use "$rp/food.dta", clear
regress food_exp income
local tcr = invttail(e(df_r), 0.025)
local rsq = e(r2)
local mss = e(mss)
local rss = e(rss)
local F = e(F)
set obs 41
replace income = 20 in 41
predict yhat in 41
predict sef in 41, stdf
predict sem in 41, stdp
pnum sec4_1 yhatx yhat[41] sef sef[41] lb yhat[41]-`tcr'*sef[41] ub yhat[41]+`tcr'*sef[41] ///
     se_mean sem[41] lwr_conf yhat[41]-`tcr'*sem[41] upr_conf yhat[41]+`tcr'*sem[41]
drop in 41
pnum sec4_2 rsq `rsq' ss_income `mss' ss_resid `rss' F `F'

gen lincome = ln(income)
regress food_exp lincome
pex sec4_3
nlcom (_b[lincome]/10) (_b[lincome]/100) (_b[lincome]/(_b[_cons] + _b[lincome]*ln(10)))
pnl sec4_3_effects

regress food_exp income
predict ehat, resid
quietly summarize ehat, detail
local jb = r(N)/6*(r(skewness)^2 + (r(kurtosis)-3)^2/4)
pnum sec4_4_jb jb `jb' p chi2tail(2,`jb')

import delimited "$rp/sim_ch04_resid.csv", clear
gen y1 = 1 + x1 + e1
regress y1 x1
pex sec4_4_lin
gen y2 = 15 - 4*x2^2 + e2
regress y2 x2
pex sec4_4_quad

use "$rp/wa_wheat.dta", clear
regress greenough time
pex sec4_4_wheat_lin
gen time3 = time^3
regress greenough time3
pex sec4_4_wheat_cubic
gen lgreenough = ln(greenough)
regress lgreenough time
pex sec4_6_wheat_log

use "$rp/cps4_small.dta", clear
gen lwage = ln(wage)
regress lwage educ
pex sec4_6
local b1 = _b[_cons]
local b2 = _b[educ]
local sig2 = e(rmse)^2
local tcr = invttail(e(df_r), 0.025)
predict lyhat5
gen yhat5 = exp(lyhat5 + `sig2'/2)
set obs 1001
replace educ = 12 in 1001
predict lnyhat in 1001
predict sef in 1001, stdf
local lny = lnyhat[1001]
local sef = sef[1001]
drop in 1001
gen educ2 = educ^2
regress wage educ2
pex sec4_6_quad
predict yhat4
quietly correlate wage yhat4
local rg4 = r(rho)^2
quietly correlate wage yhat5
local rg5 = r(rho)^2
local yn = exp(`b1' + 12*`b2')
pnum sec4_6_pred g 100*`b2' yhatn `yn' yhatc exp(`b1'+12*`b2'+`sig2'/2) DyDx `b2'*`yn' rg4 `rg4' rg5 `rg5' ///
     sef `sef' lowb exp(`lny'-`tcr'*`sef') upb exp(`lny'+`tcr'*`sef')

use "$rp/newbroiler.dta", clear
gen lq = ln(q)
gen lp = ln(p)
regress lq lp
pex sec4_7
predict lqhat
gen yhatc = exp(lqhat + e(rmse)^2/2)
quietly correlate q yhatc
psc sec4_7_rgsq r(rho)^2

parity_close
