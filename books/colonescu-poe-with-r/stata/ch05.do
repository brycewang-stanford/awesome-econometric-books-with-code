* Colonescu, Principles of Econometrics with R, Chapter 5 (ch05.do).
clear all
do rp_setup.do
parity_open ch05

use "$rp/andy.dta", clear
psum sec5_2_summ sales price advert
regress sales price advert
pex sec5_2
margins, at(price=(5 5.5 6)) atmeans
pmg sec5_2_effect
regress sales price advert
matrix V = e(V)
local SSE = e(rss)
local SSR = e(mss)
local df = e(df_r)
pnum sec5_3_vcov varb1 V[3,3] varb2 V[1,1] varb3 V[2,2] covb1b2 V[3,1] covb1b3 V[3,2] covb2b3 V[1,2] ///
     sighat2 e(rmse)^2 SSE `SSE' SST `SSE'+`SSR' SSR `SSR'
matrix T = r(table)
pnum sec5_3_ci lowb2 T[5,1] upb2 T[6,1] lowb3 T[5,2] upb3 T[6,2]
lincom -0.4*price + 0.8*advert, level(90)
plc sec5_3_L
pnum sec5_3_L_ci lowbL r(lb) upbL r(ub)

lincom price
local tp = r(t)
local pp = r(p)
lincom advert
local ta = r(t)
local pa = r(p)
lincom advert - 1
local ta1 = r(t)
lincom -0.2*price - 0.5*advert
local tA = r(t)
test -0.2*price = 0.5*advert
pnum sec5_4 t_price `tp' p_price `pp' t_advert `ta' p_advert `pa' p_left_price 1-ttail(`df',`tp') ///
     t_advert1 `ta1' p_advert1 ttail(`df',`ta1') t_A `tA' p_A ttail(`df',`tA') F r(F) p_F r(p)

regress sales price
local ssp = e(mss)
pnum sec5_7 rsq `SSR'/(`SSE'+`SSR') ss_price `ssp' ss_advert `SSR'-`ssp' ss_resid `SSE'

gen advert2 = advert^2
regress sales price advert advert2
pex sec5_2_quad
lincom advert + 2*advert2*0.5
local e1 = r(estimate)
local s1 = r(se)
lincom advert + 2*advert2*2
file write pfile "sec5_5_dsda,est1," %21.0g (`e1') "," %21.0g (`s1') _n
file write pfile "sec5_5_dsda,est2," %21.0g (r(estimate)) "," %21.0g (r(se)) _n
nlcom (1 - _b[advert])/(2*_b[advert2])
pnl sec5_5_opt

use "$rp/pizza4.dta", clear
regress pizza age income c.age#c.income
pex sec5_6_pizza
lincom age + 25*c.age#c.income
local e1 = r(estimate)
local s1 = r(se)
lincom age + 90*c.age#c.income
file write pfile "sec5_6_dpda,est1," %21.0g (`e1') "," %21.0g (`s1') _n
file write pfile "sec5_6_dpda,est2," %21.0g (r(estimate)) "," %21.0g (r(se)) _n

use "$rp/cps4_small.dta", clear
gen lwage = ln(wage)
gen exper2 = exper^2
quietly summarize educ
local me = r(mean)
quietly summarize exper
local mx = r(mean)
regress lwage educ exper c.educ#c.exper exper2
pex sec5_6_wage
lincom 100*exper + 100*`me'*c.educ#c.exper + 200*`mx'*exper2
plc sec5_6_pdwdex

parity_close
