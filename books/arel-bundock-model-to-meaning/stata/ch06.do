* Arel-Bundock, Model to Meaning (2026), Chapter 6 -- Stata reference run.
* Counterfactual comparisons after a logit with interactions (Thornton 2008)
* and after a linear model of the penguins data, with margins.
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
parity_open ch06

m2muse thornton
local rhs i.agecat i.incentive i.incentive#i.agecat c.distance i.incentive#c.distance
logit outcome `rhs'
pex sec6_1_logit
estimates store m
gen byte used = e(sample)

* 6.1 risk difference, ratio, lift at distance 2, age 18 to 35
margins, dydx(incentive) at(distance = 2 agecat = 2 incentive = 1) post
pex sec6_1_1_rd
estimates restore m
margins incentive, at(distance = 2 agecat = 2) post
nlcom _b[1.incentive] / _b[0.incentive]
prow sec6_1_2_ratio r1 r(b)[1,1] sqrt(r(V)[1,1])
nlcom (_b[1.incentive] - _b[0.incentive]) / _b[0.incentive]
prow sec6_1_2_lift r1 r(b)[1,1] sqrt(r(V)[1,1])
estimates restore m
* log odds ratio of the average counterfactual predictions
margins incentive, post
nlcom ln((_b[1.incentive] / (1 - _b[1.incentive])) / (_b[0.incentive] / (1 - _b[0.incentive])))
prow sec6_1_2_lnor r1 r(b)[1,1] sqrt(r(V)[1,1])
estimates restore m

* 6.2.1 focal variables
margins incentive, at(distance = 2 agecat = 2) post
lincom _b[0.incentive] - _b[1.incentive]
prow sec6_2_1_1_rev r1 r(estimate) r(se)
estimates restore m
margins, dydx(agecat) at(distance = 2 incentive = 1) post
pex sec6_2_1_2_agecat
estimates restore m
* numeric focal variable: contrasts between two profiles
capture program drop dcontrast
program define dcontrast
    args id lo hi
    margins, at(distance = `lo' agecat = 2 incentive = 1) at(distance = `hi' agecat = 2 incentive = 1) post
    lincom _b[2._at] - _b[1._at]
    prow `id' r1 r(estimate) r(se)
    estimates restore m
end
dcontrast sec6_2_1_3_distance 2 3
dcontrast sec6_2_1_3_d5 2 7
summarize distance if used
local dm = r(mean)
local dsd = r(sd)
local sdlo = `dm' - `dsd' / 2
local sdhi = `dm' + `dsd' / 2
dcontrast sec6_2_1_3_sd `sdlo' `sdhi'
dcontrast sec6_2_1_3_0to3 0 3
* quartiles as R's quantile(type = 7)
preserve
keep if used
sort distance
local n = _N
foreach p in 25 75 {
    local h = (`n' - 1) * `p' / 100 + 1
    local lo = floor(`h')
    local q`p' = distance[`lo'] + (`h' - `lo') * (distance[`lo' + 1] - distance[`lo'])
}
local dmin = distance[1]
local dmax = distance[_N]
restore
dcontrast sec6_2_1_3_iqr `q25' `q75'
dcontrast sec6_2_1_3_minmax `dmin' `dmax'
* cross-comparison: incentive 0 -> 1 and distance 2 -> 3
margins, at(distance = 2 agecat = 2 incentive = 0) at(distance = 3 agecat = 2 incentive = 1) post
lincom _b[2._at] - _b[1._at]
prow sec6_2_1_4_cross r1 r(estimate) r(se)
estimates restore m

* 6.2.2 adjustment variables: unit-level effects of the first four participants
gen long k = sum(used) if used
forvalues j = 1/4 {
    margins if k == `j', dydx(incentive)
    prow sec6_2_2_1_unit r`j' r(b)[1,2] sqrt(r(V)[2,2])
}
egen mode_age = mode(agecat) if used
summarize mode_age, meanonly
local ma = r(mean)
margins, dydx(incentive) at(agecat = (1 2 3) distance = `dm' incentive = 1) post
pex sec6_2_2_2_grid, eq(1.incentive)
estimates restore m
margins, dydx(incentive) at(agecat = `ma' distance = `dm' incentive = 1) post
pex sec6_2_2_3_mean
estimates restore m
margins, dydx(incentive) at(agecat = (1 2 3) distance = `dm') post
pex sec6_2_2_4_balanced, eq(1.incentive)
estimates restore m

* 6.3 aggregation
margins, dydx(incentive) post
pex sec6_3_avg
estimates restore m
margins, dydx(incentive) over(agecat) post
pex sec6_3_by_agecat, eq(1.incentive)
* 6.5 test: youngest vs oldest
lincom _b[1.incentive:1.agecat] - _b[1.incentive:3.agecat]
prow sec6_5_test r1 r(estimate) r(se)
estimates restore m
margins if incentive == 1, dydx(incentive) post
pex sec6_3_att
estimates restore m

* 6.4 standard errors clustered by village; StatsPAI's order: agecat, incentive, distance (+1)
logit outcome `rhs', vce(cluster village)
estimates store mc
margins, dydx(agecat incentive) post
prow sec6_4_cluster r1 _b[2.agecat] _se[2.agecat]
prow sec6_4_cluster r2 _b[3.agecat] _se[3.agecat]
prow sec6_4_cluster r3 _b[1.incentive] _se[1.incentive]
estimates restore mc
margins, at(distance = generate(distance)) at(distance = generate(distance + 1)) post
lincom _b[2._at] - _b[1._at]
prow sec6_4_cluster r4 r(estimate) r(se)

* 6.3.1 penguins
m2muse penguins
regress flipper_length_mm i.species c.body_mass_g i.species#c.body_mass_g
pex sec6_3_1_lm
estimates store f
margins, over(species) post
pex sec6_3_1_by_species
estimates restore f
margins species, post
pex sec6_3_1_cf
lincom _b[2.species] - _b[1.species]
prow sec6_3_1_seq r1 r(estimate) r(se)
lincom _b[3.species] - _b[2.species]
prow sec6_3_1_seq r2 r(estimate) r(se)

parity_close
