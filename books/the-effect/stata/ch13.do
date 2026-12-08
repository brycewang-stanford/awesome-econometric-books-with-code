* The Effect (2e), Chapter 13: regression -- Stata reference run of the
* chapter's code. The bootstrap standard errors and the cross-validated
* lasso (random folds) are left out; the regression run after the lasso is
* compared.
clear all
do effect_setup.do
parity_open ch13

use "$fx/restaurant_inspections.dta", clear
by business_name, sort: generate NumberofLocations = _N
psum ex13_1_summ inspection_score NumberofLocations year weekend
regress inspection_score NumberofLocations
pex ex13_2_m1
regress inspection_score NumberofLocations year
pex ex13_3_m2

use "$fx/restaurant_inspections.dta", clear
regress inspection_score c.numberoflocations##c.numberoflocations year
pex ex13_4_poly
margins, dydx(numberoflocations) at(numberoflocations = 100)
pmg ex13_5_poly_margins
regress inspection_score i.weekend c.numberoflocations i.weekend#c.numberoflocations year
pex ex13_6_inter
margins, dydx(numberoflocations) at(weekend = 1)
pmg ex13_7_inter_margins
logit weekend year
pex ex13_8_logit
margins, dydx(year)
pmg ex13_9_logit_margins

regress inspection_score weekend year, vce(hc3)
pex ex13_10_hc3
* 1st edition (2021) of the book: the same regression with ", robust" (HC1)
regress inspection_score weekend year, robust
pex ex13_10_robust1e

preserve
collapse (mean) weekend inspection_score, by(year)
keep if year <= 2009
tsset year
newey inspection_score weekend, lag(3)
pex ex13_11_newey
restore

regress inspection_score weekend year, vce(cluster weekend)
pex ex13_12_cluster

preserve
generate Num_Inspections = 1
collapse (mean) inspection_score (min) year (sum) Num_Inspections, by(business_name)
regress inspection_score year [aw = Num_Inspections]
pex ex13_13_aweight
restore

regress inspection_score c.numberoflocations##c.year c.year##c.weekend ///
    c.numberoflocations#c.year#c.weekend c.numberoflocations#c.numberoflocations c.year#c.year
pex ex13_14_postlasso
parity_close
