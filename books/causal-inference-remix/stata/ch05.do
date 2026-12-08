* Cunningham, Causal Inference: The Remix (2026), Chapter 5 -- Stata reference run.
* The book's code (titanic, subclassification, nearest-neighbour matching,
* nnmatch1.do, fwl.do, dw_ipw.do) plus the export lines. fwl.do reads the
* NumPy draws that rmx_data.py writes to $remix/csv.
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
if "$remix" == "" global remix "~/.cache/remix-data"
parity_open ch05

* 5.4 Titanic: simple difference and balance
use "$remix/titanic.dta", clear
gen female = (sex==0)
gen d = (class==1)
summarize survived if d==1
local ey1 = r(mean)
summarize survived if d==0
local ey0 = r(mean)
pnum sec5_4_sdo ey1 `ey1' ey0 `ey0' sdo `ey1'-`ey0'
regress survived d
pex sec5_4_reg
summarize age if d==1
local a1 = r(mean)
summarize age if d==0
local a0 = r(mean)
summarize female if d==1
local f1 = r(mean)
summarize female if d==0
local f0 = r(mean)
pnum sec5_4_balance age_d1 `a1' age_d0 `a0' female_d1 `f1' female_d0 `f0'

* 5.4 Subclassification (the book's titanic subclassification code)
use "$remix/titanic.dta", clear
gen adult_male = (sex==1 & age==1)
gen adult_female = (sex==0 & age==1)
gen child_male = (sex==1 & age==0)
gen child_female = (sex==0 & age==0)
gen first_class = (class==1)
foreach s in adult_female adult_male child_male child_female {
    su survived if `s'==1 & first_class==1
    local m1 = r(mean)
    su survived if `s'==1 & first_class==0
    local diff_`s' = `m1' - r(mean)
    count if `s'==1
    local wate_`s' = r(N)/_N
    count if `s'==1 & first_class==1
    local n1 = r(N)
    count if first_class==1
    local watt_`s' = `n1'/r(N)
    count if `s'==1 & first_class==0
    local n0 = r(N)
    count if first_class==0
    local watu_`s' = `n0'/r(N)
}
foreach p in ate att atu {
    local `p' = 0
    foreach s in adult_female adult_male child_male child_female {
        local `p' = ``p'' + `w`p'_`s''*`diff_`s''
    }
}
pnum sec5_4_strat ate `ate' att `att' atu `atu'

* 5.6 Nearest neighbours in two dimensions
use "$remix/nnmatch_distance.dta", clear
teffects nnmatch (earnings age gpa) (treat), atet metric(euclidean)
pest sec5_6_euclid el(e(b),1,1) sqrt(el(e(V),1,1)) e(N)
teffects nnmatch (earnings age gpa) (treat), atet metric(maha)
pest sec5_6_maha el(e(b),1,1) sqrt(el(e(V),1,1)) e(N)

* 5.7 nnmatch1.do
clear
input str5 person y1 y0 d age
"Andy"  200 . 1 23
"Betty" 250 . 1 27
"Chad"  150 . 1 29
"Doug"  300 . 1 22
"Edith" . 225 0 27
"Fred"  . 500 0 32
"Gina"  . 200 0 26
"Hank"  . 190 0 26
"Inez"  . 180 0 28
"Janet" . 140 0 29
end
gen earnings = d*y1 if d==1
replace earnings = (1-d)*y0 if d==0
teffects nnmatch (earnings age) (d), nn(1) atet
pest sec5_7_nnmatch el(e(b),1,1) sqrt(el(e(V),1,1)) e(N)

* 5.9 Frisch-Waugh-Lovell (fwl.do)
import delimited using "$remix/csv/fwl.csv", clear asdouble
reg d age gpa
pex sec5_9_aux
predict double dhat
gen double dtilde = d - dhat
reg earnings dtilde
pex sec5_9_fwl
reg earnings age gpa d
pex sec5_9_long

* 5.10 NSW (dw_ipw.do)
use "$remix/nsw_mixtape.dta", clear
reg re78 treat
pex sec5_10_exp
reg re75 treat
pex sec5_10_exp_re75
drop if treat==0
append using "$remix/cps_mixtape.dta"
gen agesq=age*age
gen agecube=age*age*age
gen edusq=educ*edu
gen u74 = 0 if re74!=.
replace u74 = 1 if re74==0
gen u75 = 0 if re75!=.
replace u75 = 1 if re75==0
gen interaction1 = educ*re74
foreach g in 1 0 {
    local list
    foreach v in age educ marr nodegree black hisp re74 re75 u74 u75 {
        summarize `v' if treat==`g'
        local list `list' `v' `r(mean)'
    }
    local suf = cond(`g'==1, "t", "c")
    pnum sec5_10_means_`suf' `list'
}
local covs age agesq agecube educ edusq marr nodegree black hisp re74 re75 u74 u75 interaction1
logit treat `covs'
pex sec5_10_logit
predict double pscore

preserve
drop if pscore<0.1
drop if pscore>0.9
gen double ipw = treat + (1-treat) * pscore/(1-pscore)
reg re78 i.treat [aw=ipw], robust
pex sec5_10_ipw
teffects psmatch (re78) (treat `covs', logit), atet nn(1)
pest sec5_10_psm el(e(b),1,1) sqrt(el(e(V),1,1)) e(N)
teffects nnmatch (re78 `covs') (treat), atet nn(1) metric(maha)
pest sec5_10_nn el(e(b),1,1) sqrt(el(e(V),1,1)) e(N)
teffects nnmatch (re78 `covs') (treat), atet nn(1) metric(maha) biasadj(`covs')
pest sec5_10_nn_bc el(e(b),1,1) sqrt(el(e(V),1,1)) e(N)
teffects ra (re78 `covs') (treat), atet
pest sec5_10_ra el(e(b),1,1) sqrt(el(e(V),1,1)) e(N)
restore

* Falsification: 1975 earnings
local covs_f age agesq agecube educ edusq marr nodegree black hisp re74 u74 interaction1
logit treat `covs_f'
pex sec5_10_logit_f
predict double new_pscore
drop if new_pscore<0.1
drop if new_pscore>0.9
gen double new_ipw = treat + (1-treat) * new_pscore/(1-new_pscore)
reg re75 i.treat [aw=new_ipw], robust
pex sec5_10_falsif_ipw
teffects psmatch (re75) (treat `covs_f', logit), atet nn(1)
pest sec5_10_falsif_psm el(e(b),1,1) sqrt(el(e(V),1,1)) e(N)
teffects nnmatch (re75 `covs_f') (treat), atet nn(1) metric(maha)
pest sec5_10_falsif_nn el(e(b),1,1) sqrt(el(e(V),1,1)) e(N)
teffects nnmatch (re75 `covs_f') (treat), atet nn(1) metric(maha) biasadj(`covs_f')
pest sec5_10_falsif_nn_bc el(e(b),1,1) sqrt(el(e(V),1,1)) e(N)
teffects ra (re75 `covs_f') (treat), atet
pest sec5_10_falsif_ra el(e(b),1,1) sqrt(el(e(V),1,1)) e(N)

parity_close
