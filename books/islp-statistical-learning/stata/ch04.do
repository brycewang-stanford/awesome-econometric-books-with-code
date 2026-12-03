* ISLP, lab of Chapter 4 (classification) -- Stata reference run (ch04.do).
clear all
do isl_setup.do
parity_open ch04

* confusion counts of predicted (0/1) against true (0/1) on the rows in `if'
capture program drop confusion
program define confusion
    syntax varlist(min=2 max=2) [if], id(string) [prefix(string) extra(string asis)]
    tokenize `varlist'
    marksample touse, novarlist
    quietly count if `touse' & `1' == 0 & `2' == 0
    local dd = r(N)
    quietly count if `touse' & `1' == 0 & `2' == 1
    local du = r(N)
    quietly count if `touse' & `1' == 1 & `2' == 0
    local ud = r(N)
    quietly count if `touse' & `1' == 1 & `2' == 1
    local uu = r(N)
    local acc = (`dd'+`uu')/(`dd'+`du'+`ud'+`uu')
    c_local cargs `prefix'down_down `dd' `prefix'down_up `du' `prefix'up_down `ud' `prefix'up_up `uu' `prefix'accuracy `acc'
    if "`id'" != "-" pnum `id' `prefix'down_down `dd' `prefix'down_up `du' `prefix'up_down `ud' `prefix'up_up `uu' `prefix'accuracy `acc' `extra'
end

use "$isl/Smarket.dta", clear
generate double up = Direction == 2
local num Year Lag1 Lag2 Lag3 Lag4 Lag5 Volume Today
quietly correlate `num'
matrix C = r(C)
local args
forvalues i = 1/8 {
    forvalues j = `=`i'+1'/8 {
        local args `args' `: word `i' of `num''_`: word `j' of `num'' C[`i',`j']
    }
}
pnum sec4_7_1_corr `args'

logit up Lag1 Lag2 Lag3 Lag4 Lag5 Volume
pex sec4_7_2_logit
predict double p, pr
generate byte pred = p > 0.5
confusion pred up, id(sec4_7_2_confusion)
drop p pred

generate byte train = Year < 2005
logit up Lag1 Lag2 Lag3 Lag4 Lag5 Volume if train
pex sec4_7_2_logit_train
predict double p, pr
generate byte pred = p > 0.5
confusion pred up if !train, id(sec4_7_2_confusion_test)
drop p pred

logit up Lag1 Lag2 if train
pex sec4_7_2_logit_lag12
predict double p, pr
generate byte pred = p > 0.5
confusion pred up if !train, id(sec4_7_2_confusion_lag12)
drop p pred
local n = _N
set obs `=`n'+2'
replace Lag1 = 1.2 in `=`n'+1'
replace Lag2 = 1.1 in `=`n'+1'
replace Lag1 = 1.5 in `=`n'+2'
replace Lag2 = -0.8 in `=`n'+2'
predict double p, pr
pnum sec4_7_2_newdata p1 p[`=`n'+1'] p2 p[`=`n'+2']
drop in `=`n'+1'/l
drop p

* --- LDA
discrim lda Lag1 Lag2 if train, group(up) priors(proportional)
estat loadings, unstandardized
matrix L = r(L_unstd)
matrix list L
local s = cond(L[1,1] > 0, -1, 1)
quietly summarize Lag1 if train & up == 0
local m01 = r(mean)
quietly summarize Lag2 if train & up == 0
local m02 = r(mean)
quietly summarize Lag1 if train & up == 1
local m11 = r(mean)
quietly summarize Lag2 if train & up == 1
local m12 = r(mean)
quietly count if train & up == 1
local nu = r(N)
quietly count if train
pnum sec4_7_3_lda mean_down_Lag1 `m01' mean_down_Lag2 `m02' mean_up_Lag1 `m11' mean_up_Lag2 `m12' prior_up `nu'/r(N) scaling_Lag1 `s'*L[1,1] scaling_Lag2 `s'*L[2,1]
predict double pd0 pd1 if !train, pr
generate byte pred = pd1 >= 0.5 if !train
quietly summarize pd1 if !train
local mp = r(mean)
quietly count if pd0 > 0.9 & !train
local n9 = r(N)
quietly summarize pd0 if !train
confusion pred up if !train, id(sec4_7_3_lda_test) extra(mean_prob_up `mp' n_down_gt_0_9 `n9' max_prob_down `r(max)')
drop pd0 pd1 pred

* --- QDA
discrim qda Lag1 Lag2 if train, group(up) priors(proportional)
predict double pq0 pq1 if !train, pr
generate byte pred = pq1 >= 0.5 if !train
quietly correlate Lag1 Lag2 if train & up == 0, covariance
matrix V = r(C)
quietly summarize pq1 if !train
local mp = r(mean)
confusion pred up if !train, id(-)
pnum sec4_7_4_qda cov_down_11 V[1,1] cov_down_12 V[1,2] cov_down_22 V[2,2] `cargs' mean_prob_up `mp'
drop pq0 pq1 pred

* --- Gaussian naive Bayes: class means, variances with divisor n_k, normal densities
local args
foreach c in 0 1 {
    local cl = cond(`c', "up", "down")
    quietly count if train & up == `c'
    generate double lp`c' = .
    foreach v in Lag1 Lag2 {
        quietly summarize `v' if train & up == `c'
        local m`c'`v' = r(mean)
        local v`c'`v' = r(Var) * (r(N) - 1) / r(N)
    }
}
quietly count if train & up == 1
local pr1 = r(N)
quietly count if train
local pr1 = `pr1' / r(N)
replace lp0 = log(1 - `pr1') + log(normalden(Lag1, `m0Lag1', sqrt(`v0Lag1'))) + log(normalden(Lag2, `m0Lag2', sqrt(`v0Lag2')))
replace lp1 = log(`pr1') + log(normalden(Lag1, `m1Lag1', sqrt(`v1Lag1'))) + log(normalden(Lag2, `m1Lag2', sqrt(`v1Lag2')))
generate double pnb = 1 / (1 + exp(lp0 - lp1))
generate byte pred = pnb >= 0.5 if !train
quietly summarize pnb if !train
local mp = r(mean)
confusion pred up if !train, id(-)
pnum sec4_7_5_nb theta_down_Lag1 `m0Lag1' theta_down_Lag2 `m0Lag2' theta_up_Lag1 `m1Lag1' theta_up_Lag2 `m1Lag2' var_down_Lag1 `v0Lag1' var_down_Lag2 `v0Lag2' var_up_Lag1 `v1Lag1' var_up_Lag2 `v1Lag2' `cargs' mean_prob_up `mp'
drop lp0 lp1 pnb pred

* --- KNN on Smarket
local args
foreach K in 1 3 {
    discrim knn Lag1 Lag2 if train, k(`K') group(up) priors(proportional)
    predict byte cl if !train, classification
    quietly count if !train & cl == up
    local a = r(N)
    quietly count if !train
    local args `args' k`K' `=`a'/r(N)'
    drop cl
}
pnum sec4_7_6_knn_smarket `args'

* --- Caravan: not compared (ties among nearest neighbours, see the chapter
* script).

* The lab's logistic regression on the Caravan training rows is not compared:
* the predictors separate the outcome quasi-completely, so the maximum-
* likelihood estimates do not exist (Stata: "convergence not achieved").

* --- Bikeshare
use "$isl/Bikeshare.dta", clear
regress bikers i.mnth i.hr i.weathersit workingday temp
pex sec4_7_7_lm
predict double fit1, xb
forvalues j = 1/11 {
    generate double mnth_s`j' = (mnth == `j') - (mnth == 12)
}
forvalues j = 1/23 {
    generate double hr_s`j' = (hr == `j') - (hr == 24)
}
regress bikers i.weathersit mnth_s* hr_s* workingday temp
pex sec4_7_7_lm_sum
predict double fit2, xb
generate double dfit = abs(fit1 - fit2)
quietly summarize dfit
local dmax = r(max)
local sm 0
forvalues j = 1/11 {
    local sm `sm' - _b[mnth_s`j']
}
local sh 0
forvalues j = 1/23 {
    local sh `sh' - _b[hr_s`j']
}
local smv = `sm'
local shv = `sh'
pnum sec4_7_7_lm_sum_last mnth_Dec `smv' hr_23 `shv'
poisson bikers i.weathersit mnth_s* hr_s* workingday temp
pex sec4_7_7_poisson
local smv = `sm'
local shv = `sh'
pnum sec4_7_7_poisson_last mnth_Dec `smv' hr_23 `shv'

parity_close
