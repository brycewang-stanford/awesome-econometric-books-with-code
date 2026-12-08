* McNulty, Handbook of Regression Modeling in People Analytics, Chapter 8 (ch08.do).
clear all
do hrpa_setup.do
parity_open ch08

import delimited using "$csv/absenteeism.csv", clear asdouble case(preserve)
local x tenure is_manager performance_rating

poisson days_absent `x'
pex ex8_1
local ll_p = e(ll)
estat ic
local aic_p = r(S)[1,5]

glm days_absent `x', family(poisson) link(log) scale(x2)
pex ex8_2

nbreg days_absent `x'
pex ex8_3
pnum ex8_3_theta alpha_nb e(alpha) theta 1/e(alpha)
local lr = 2*(e(ll) - `ll_p')
estat ic
pnum ex8_4 lr `lr' aic_poisson `aic_p' aic_nb r(S)[1,5]

local N = _N
set obs `=`N'+3'
replace tenure = 2 in `=`N'+1'
replace is_manager = 0 in `=`N'+1'
replace performance_rating = 4 in `=`N'+1'
replace tenure = 25 in `=`N'+2'
replace is_manager = 1 in `=`N'+2'
replace performance_rating = 3 in `=`N'+2'
replace tenure = 15 in `=`N'+3'
replace is_manager = 0 in `=`N'+3'
replace performance_rating = 3 in `=`N'+3'
predict double mu, n
pnum ex8_5 mu1 mu[`N'+1] mu2 mu[`N'+2] mu3 mu[`N'+3]
drop in `=`N'+1'/l

zip days_absent `x', inflate(`x')
pex ex8_6
pex ex8_6_inflate, eq(inflate)

zinb days_absent `x', inflate(`x')
pex ex8_7
pex ex8_7_inflate, eq(inflate)
psc ex8_7_alpha exp(_b[/lnalpha])

parity_close
