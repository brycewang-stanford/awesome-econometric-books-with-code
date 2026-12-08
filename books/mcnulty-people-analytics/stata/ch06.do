* McNulty, Handbook of Regression Modeling in People Analytics, Chapter 6 (ch06.do).
clear all
do hrpa_setup.do
parity_open ch06

import delimited using "$csv/health_insurance.csv", clear asdouble case(preserve)
encode product, gen(prod)
encode gender, gen(gen)
rename gender gender_s
rename gen gender
gen byte product_A = product == "A"

logit product_A i.gender age household position_level absent
pex ex6_1
logit product_A i.gender age household position_level
pex ex6_2

mlogit prod i.gender age household position_level absent, baseoutcome(1)
pex ex6_3_B, eq(B)
pex ex6_3_C, eq(C)
estat ic
local aic_full = r(S)[1,5]

mlogit prod i.gender age household position_level absent, baseoutcome(2)
pex ex6_4, eq(C)

mlogit prod i.gender age household position_level, baseoutcome(1)
pex ex6_5_B, eq(B)
pex ex6_5_C, eq(C)
local cs = 1 - exp(2*(e(ll_0) - e(ll))/e(N))
estat ic
pnum ex6_5_fit aic_full `aic_full' aic_simple r(S)[1,5] mcfadden e(r2_p) coxsnell `cs' nagelkerke `cs'/(1-exp(2*e(ll_0)/e(N)))

parity_close
