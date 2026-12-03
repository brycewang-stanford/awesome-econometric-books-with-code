* Colonescu, Principles of Econometrics with R, Chapter 8 (ch08.do).
clear all
do rp_setup.do
parity_open ch08

use "$rp/food.dta", clear
regress food_exp income
estat hettest, rhs iid
psc sec8_2_bptest r(chi2)
predict ehat, resid
gen ressq = ehat^2
regress ressq income
local c1 = e(N)*e(r2)
gen income2 = income^2
regress ressq income income2
local c2 = e(N)*e(r2)
pnum sec8_2_bp chisq1 `c1' p1 chi2tail(1,`c1') chisqcr invchi2tail(1,0.05) chisq2 `c2' p2 chi2tail(2,`c2')

quietly summarize income, detail
local med = r(p50)
regress food_exp income if income <= `med'
local sl = e(rmse)^2
local dl = e(df_r)
regress food_exp income if income >= `med'
local sh = e(rmse)^2
local dh = e(df_r)
pnum sec8_2_gq_food fstat `sh'/`sl' Fc invFtail(`dh',`dl',0.05) pval Ftail(`dh',`dl',`sh'/`sl')

regress food_exp income, vce(robust)
pex sec8_3_hc1
regress food_exp income [aweight=1/income]
pex sec8_4_wls

regress food_exp income
gen lehatsq = ln(ehat^2)
gen lincome = ln(income)
regress lehatsq lincome
pex sec8_6_var
predict lv
gen wf = 1/exp(lv)
regress food_exp income [aweight=wf]
pex sec8_6_fgls

use "$rp/cps2.dta", clear
regress wage educ exper if metro == 1
local s1 = e(rmse)^2
local d1 = e(df_r)
pex sec8_5_metro
regress wage educ exper if metro == 0
local s0 = e(rmse)^2
local d0 = e(df_r)
pex sec8_5_rural
pnum sec8_2_gq_cps2 fstat `s1'/`s0' Flc invF(`d1',`d0',0.025) Fuc invF(`d1',`d0',0.975) Fc invF(`d1',`d0',0.95)
gen wght = cond(metro == 0, 1/`s0', 1/`s1')
regress wage educ exper metro [aweight=wght]
pex sec8_5_fgls
regress wage educ exper metro, vce(hc3)
pex sec8_5_hc3

use "$rp/andy.dta", clear
regress sales price advert
estat hettest, rhs iid
psc sec8_3_andy_bp r(chi2)
test price + advert = 0
psc sec8_3_lh r(F)
regress sales price advert, vce(robust)
test price + advert = 0
psc sec8_3_lh_robust r(F)

use "$rp/coke.dta", clear
regress coke pratio disp_coke disp_pepsi, vce(robust)
pex sec8_7_hc1
regress coke pratio disp_coke disp_pepsi
predict p
gen pt = min(max(p, 0.01), 0.99)
gen w_trunc = 1/(pt*(1-pt))
regress coke pratio disp_coke disp_pepsi [aweight=w_trunc]
pex sec8_7_trunc
gen w_omit = 1/(p*(1-p)) if p >= 0.01 & p <= 0.99
regress coke pratio disp_coke disp_pepsi [aweight=w_omit]
pex sec8_7_omit

parity_close
