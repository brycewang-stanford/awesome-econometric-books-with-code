* Arel-Bundock, Model to Meaning (2026), Chapter 5 -- Stata reference run.
* Predictions after a logit (Thornton 2008), with margins.
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
parity_open ch05

m2muse thornton

* 5.1 logit outcome ~ incentive + agecat; predictions on two profiles
logit outcome i.agecat incentive
pex sec5_1_logit
estimates store m1
local lty = _b[_cons] + _b[incentive] + _b[2.agecat]
local lco = _b[_cons] + _b[3.agecat]
pnum sec5_1_byhand link_ty `lty' link_co `lco' pr_ty invlogit(`lty') pr_co invlogit(`lco')
margins, at(agecat = 2 incentive = 1) at(agecat = 3 incentive = 0) predict(xb) post
pex sec5_1_link
estimates restore m1
margins, at(agecat = 2 incentive = 1) at(agecat = 3 incentive = 0) post
pex sec5_1_pr

* 5.2 add distance
logit outcome i.agecat incentive distance
pex sec5_2_logit
estimates store m2
gen byte used = e(sample)
* fitted values of the first four participants of the estimation sample
predictnl double phat = invlogit(xb()) if used, se(sephat)
gen long k = sum(used) if used
forvalues j = 1/4 {
    summarize phat if k == `j', meanonly
    local b = r(mean)
    summarize sephat if k == `j', meanonly
    prow sec5_2_1_fitted r`j' `b' r(mean)
}
summarize distance if used
local dm = r(mean)
egen mode_age = mode(agecat) if used
egen mode_inc = mode(incentive) if used
summarize mode_age, meanonly
local ma = r(mean)
summarize mode_inc, meanonly
local mi = r(mean)

* 5.2.2 interesting grids
margins, at(distance = `dm' agecat = 2 incentive = (0 1)) post
pex sec5_2_2_grid
estimates restore m2
margins, at(distance = 2 agecat = (1 2 3) incentive = 1) post
pex sec5_2_2_grid2
estimates restore m2
* 5.2.3 mean/mode grid; 5.2.4 balanced grid
margins, at(distance = `dm' agecat = `ma' incentive = `mi') post
prow sec5_2_3_mean r1 _b[_cons] _se[_cons]
estimates restore m2
margins, at(agecat = 1 incentive = 0 distance = `dm') at(agecat = 1 incentive = 1 distance = `dm') ///
         at(agecat = 2 incentive = 0 distance = `dm') at(agecat = 2 incentive = 1 distance = `dm') ///
         at(agecat = 3 incentive = 0 distance = `dm') at(agecat = 3 incentive = 1 distance = `dm') post
pex sec5_2_4_balanced
forvalues a = 1/3 {
    local j0 = 2 * `a' - 1
    local j1 = 2 * `a'
    lincom (_b[`j0'._at] + _b[`j1'._at]) / 2
    prow sec5_3_balanced_agecat r`a' r(estimate) r(se)
}
estimates restore m2

* 5.3 aggregation
margins, post
prow sec5_3_avg r1 _b[_cons] _se[_cons]
estimates restore m2
margins, over(agecat) post
pex sec5_3_by_agecat
* 5.5.1 tests on the average predictions by age
lincom _b[3.agecat] - _b[2.agecat]
prow sec5_5_1_diff32 h1 r(estimate) r(se)
lincom _b[2.agecat] - _b[1.agecat]
prow sec5_5_1_seq h1 r(estimate) r(se)
lincom _b[3.agecat] - _b[2.agecat]
prow sec5_5_1_seq h2 r(estimate) r(se)
lincom _b[2.agecat] - _b[1.agecat]
prow sec5_5_1_ref h1 r(estimate) r(se)
lincom _b[3.agecat] - _b[1.agecat]
prow sec5_5_1_ref h2 r(estimate) r(se)
lincom _b[3.agecat] - _b[1.agecat]
prow sec5_5_2_diff31 h1 r(estimate) r(se)
estimates restore m2
margins, over(incentive) post
pex sec5_3_by_incentive
estimates restore m2
margins, at(incentive = (0 1)) post
pex sec5_3_cf_incentive
pnum sec5_3_byhand p0 _b[1._at] p1 _b[2._at]
estimates restore m2
margins, over(incentive agecat) post
pex sec5_5_1_by2
lincom _b[0.incentive#2.agecat] - _b[0.incentive#1.agecat]
prow sec5_5_1_seqby h1 r(estimate) r(se)
lincom _b[0.incentive#3.agecat] - _b[0.incentive#2.agecat]
prow sec5_5_1_seqby h2 r(estimate) r(se)
lincom _b[1.incentive#2.agecat] - _b[1.incentive#1.agecat]
prow sec5_5_1_seqby h3 r(estimate) r(se)
lincom _b[1.incentive#3.agecat] - _b[1.incentive#2.agecat]
prow sec5_5_1_seqby h4 r(estimate) r(se)

* 5.4 standard errors clustered by village
logit outcome i.agecat incentive distance, vce(cluster village)
margins, over(incentive) post
pex sec5_4_cluster

parity_close
