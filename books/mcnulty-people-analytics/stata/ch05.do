* McNulty, Handbook of Regression Modeling in People Analytics, Chapter 5 (ch05.do).
clear all
do hrpa_setup.do
parity_open ch05

import delimited using "$csv/salespeople.csv", clear asdouble case(preserve)
keep if !missing(promoted, sales, customer_rate, performance)

logit promoted sales
pex ex5_1
estat ic
local aic_sales = r(S)[1,5]

logit promoted i.performance sales customer_rate
pex ex5_2
estat ic
local aic_full = r(S)[1,5]

logit promoted sales customer_rate
pex ex5_3
estat ic
local aic_simple = r(S)[1,5]
predict double phat, pr
quietly summarize phat if promoted == 1
local m1 = r(mean)
quietly summarize phat if promoted == 0
local m0 = r(mean)
local cs = 1 - exp(2*(e(ll_0) - e(ll))/e(N))
pnum ex5_4 mcfadden e(r2_p) coxsnell `cs' nagelkerke `cs'/(1-exp(2*e(ll_0)/e(N))) tjur `m1'-`m0'
estat gof, group(10)
pnum ex5_5 chi2 r(chi2) df r(df) p r(p)

* AIC of the three models (one example)
pnum ex5_6 sales_model `aic_sales' simpler_model `aic_simple' full_model `aic_full'

local N = _N
set obs `=`N'+3'
replace sales = 420 in `=`N'+1'
replace customer_rate = 3.4 in `=`N'+1'
replace sales = 510 in `=`N'+2'
replace customer_rate = 2.3 in `=`N'+2'
replace sales = 710 in `=`N'+3'
replace customer_rate = 4.2 in `=`N'+3'
predict double pnew, pr
pnum ex5_7 p1 pnew[`N'+1] p2 pnew[`N'+2] p3 pnew[`N'+3]

parity_close
