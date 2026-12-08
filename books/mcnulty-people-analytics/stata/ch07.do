* McNulty, Handbook of Regression Modeling in People Analytics, Chapter 7 (ch07.do).
clear all
do hrpa_setup.do
parity_open ch07

import delimited using "$csv/soccer.csv", clear asdouble case(preserve)
gen byte disc = cond(discipline == "None", 0, cond(discipline == "Yellow", 1, 2))
drop discipline
rename disc discipline
foreach v in position country result {
    encode `v', gen(`v'_f)
    drop `v'
    rename `v'_f `v'
}

ologit discipline i.position i.country i.level i.result n_yellow_25 n_red_25
pex ex7_1
pex ex7_1_cut, eq(/)
local cs = 1 - exp(2*(e(ll_0) - e(ll))/e(N))
estat ic
pnum ex7_3 mcfadden e(r2_p) coxsnell `cs' nagelkerke `cs'/(1-exp(2*e(ll_0)/e(N))) aic r(S)[1,5]
* Brant-Wald test (spost13)
brant, detail
matrix B = r(ivtests)
local list
forvalues i = 1/8 {
    local list `list' t`i' B[`i',1]
}
pnum ex7_5 `list' all r(chi2)

ologit discipline n_yellow_25 n_red_25
pex ex7_2
pex ex7_2_cut, eq(/)

gen byte yellow_plus = discipline >= 1
gen byte red = discipline == 2
logit yellow_plus i.position i.result i.country i.level n_yellow_25 n_red_25
pex ex7_4_yellowplus
logit red i.position i.result i.country i.level n_yellow_25 n_red_25
pex ex7_4_red

parity_close
