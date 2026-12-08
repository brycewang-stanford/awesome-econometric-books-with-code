* Arel-Bundock, Model to Meaning (2026), Chapter 7 -- Stata reference run.
* Slopes with margins, dydx(): a simulated logit (NumPy draws written by
* m2m_data.py) and the Thornton logit with a cubic in distance.
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
parity_open ch07

* 7.1.2 simulated logit
m2muse logit_sim
logit Y X
pex sec7_1_2_logit
foreach v in -5 0 10 {
    local s`=cond(`v' < 0, "m", "")'`=abs(`v')' = _b[X] * exp(-(_b[_cons] + _b[X] * `v')) / (1 + exp(-(_b[_cons] + _b[X] * `v')))^2
}
pnum sec7_1_2_byhand x-5 `sm5' x0 `s0' x10 `s10'
margins, dydx(X) at(X = (-5 0 10)) post
pex sec7_1_2_slopes

* 7.2 Thornton: outcome ~ incentive * distance * I(distance^2)
m2muse thornton
local rhs c.incentive c.distance c.incentive#c.distance c.distance#c.distance ///
    c.incentive#c.distance#c.distance c.distance#c.distance#c.distance ///
    c.incentive#c.distance#c.distance#c.distance
logit outcome `rhs'
pex sec7_2_logit
estimates store m
gen byte used = e(sample)
margins, dydx(distance) at(incentive = 1 distance = 1) post
prow sec7_2_1_grid r1 _b[distance] _se[distance]
estimates restore m
summarize distance if used
local dm = r(mean)
egen mode_inc = mode(incentive) if used
summarize mode_inc, meanonly
local mi = r(mean)
margins, dydx(distance) at(incentive = `mi' distance = `dm') post
prow sec7_2_2_mean r1 _b[distance] _se[distance]
estimates restore m
gen long k = sum(used) if used
forvalues j = 1/4 {
    margins if k == `j', dydx(distance)
    prow sec7_2_2_unit r`j' r(b)[1,1] sqrt(r(V)[1,1])
}

* 7.3 aggregation, 7.5 test
margins, dydx(distance) post
prow sec7_3_avg r1 _b[distance] _se[distance]
estimates restore m
margins, dydx(distance) over(incentive) post
pex sec7_3_by_incentive
lincom _b[distance:0.incentive] - _b[distance:1.incentive]
prow sec7_5_test r1 r(estimate) r(se)

* 7.4 clustered by village
logit outcome `rhs', vce(cluster village)
margins, dydx(distance) post
prow sec7_4_cluster r1 _b[distance] _se[distance]

parity_close
