* Cunningham, Causal Inference: The Mixtape (2021), Chapter 5 -- Stata reference run.
* The book's code (titanic.do, titanic_subclassification.do, training_example.do,
* training_bias_reduction.do, nsw_experimental.do, nsw_pscore.do, ipw.do, dw.do,
* teffects_nn.do, teffects_ipw.do, cem.do) plus the export lines.
* Packages: cem (ssc install cem).
version 18
clear
set more off
adopath + "../../../tools/stata"
if "$mixtape" == "" global mixtape "https://github.com/scunning1975/mixtape/raw/master"
parity_open ch05

* 5.1 Titanic: simple difference and subclassification (titanic.do, titanic_subclassification.do)
use "$mixtape/titanic.dta", clear
gen female = (sex == 0)
gen male = (sex == 1)
gen     s = 1 if (female == 1 & age == 1)
replace s = 2 if (female == 1 & age == 0)
replace s = 3 if (female == 0 & age == 1)
replace s = 4 if (female == 0 & age == 0)
gen     d = 1 if class == 1
replace d = 0 if class != 1
summarize survived if d == 1
gen ey1 = r(mean)
summarize survived if d == 0
gen ey0 = r(mean)
gen sdo = ey1 - ey0
psc ex5_1_sdo sdo[1]
forvalues k = 1/4 {
    su survived if s == `k' & d == 1
    local ey`k'1 = r(mean)
    su survived if s == `k' & d == 0
    local ey`k'0 = r(mean)
    local diff`k' = `ey`k'1' - `ey`k'0'
    count if s == `k' & d == 0
    local n`k' = r(N)
}
count if d == 0
local n0 = r(N)
* the book types the weights in: 281/1876, 44/1876, 1492/1876, 59/1876
di "weights: `n1' `n2' `n3' `n4' / `n0'"
local wate = `diff1'*`n1'/`n0' + `diff2'*`n2'/`n0' + `diff3'*`n3'/`n0' + `diff4'*`n4'/`n0'
psc ex5_1_wate `wate'

* 5.2 Matching on age (training_example.do). The file is laid out like a
* spreadsheet: earnings_treat is stored as text and rows 21-25 hold summary
* lines, so the means are taken over the unit rows only.
use "$mixtape/training_example.dta", clear
gen e_treat = real(earnings_treat) if unit_treat < .
su e_treat
local yt = r(mean)
su earnings_control if unit_control < .
local yc = r(mean)
su earnings_matched if unit_matched < .
local ym = r(mean)
psc ex5_2_sdo `yt' - `yc'
psc ex5_2_att `yt' - `ym'

* 5.3 Bias adjustment (training_bias_reduction.do)
use "$mixtape/training_bias_reduction.dta", clear
reg Y X
pex ex5_3_bias_reg

* 5.4 NSW experimental estimate (nsw_experimental.do)
use "$mixtape/nsw_mixtape.dta", clear
su re78 if treat
gen y1 = r(mean)
su re78 if treat == 0
gen y0 = r(mean)
gen ate = y1 - y0
psc ex5_4_ate ate[1]

* 5.5 Propensity score, NSW treated + CPS controls (nsw_pscore.do)
use "$mixtape/nsw_mixtape.dta", clear
drop if treat == 0
append using "$mixtape/cps_mixtape.dta"
gen agesq = age*age
gen agecube = age*age*age
gen edusq = educ*edu
gen u74 = 0 if re74 != .
replace u74 = 1 if re74 == 0
gen u75 = 0 if re75 != .
replace u75 = 1 if re75 == 0
gen interaction1 = educ*re74
gen re74sq = re74^2
gen re75sq = re75^2
gen interaction2 = u74*hisp
logit treat age agesq agecube educ edusq marr nodegree black hisp re74 re75 u74 u75 interaction1
pex ex5_5_logit
predict pscore
su pscore if treat == 1
psc ex5_5_ps_treat r(mean)
su pscore if treat == 0
psc ex5_5_ps_control r(mean)
tempfile main
save "`main'", replace

* 5.6 Inverse probability weighting by hand (ipw.do)
gen d1 = treat/pscore
gen d0 = (1-treat)/(1-pscore)
egen s1 = sum(d1)
egen s0 = sum(d0)
gen y1 = treat*re78/pscore
gen y0 = (1-treat)*re78/(1-pscore)
gen ht = y1 - y0
replace y1 = (treat*re78/pscore)/(s1/_N)
replace y0 = ((1-treat)*re78/(1-pscore))/(s0/_N)
gen norm = y1 - y0
su ht
psc ex5_6_ht r(mean)
su norm
psc ex5_6_norm r(mean)
drop d1 d0 s1 s0 y1 y0 ht norm
drop if pscore <= 0.1
drop if pscore >= 0.9
gen d1 = treat/pscore
gen d0 = (1-treat)/(1-pscore)
egen s1 = sum(d1)
egen s0 = sum(d0)
gen y1 = treat*re78/pscore
gen y0 = (1-treat)*re78/(1-pscore)
gen ht = y1 - y0
replace y1 = (treat*re78/pscore)/(s1/_N)
replace y0 = ((1-treat)*re78/(1-pscore))/(s0/_N)
gen norm = y1 - y0
su ht
psc ex5_6_ht_trim r(mean)
su norm
psc ex5_6_norm_trim r(mean)

* 5.7 ATT weighting by hand (dw.do)
use "`main'", clear
gen weight = (treat - pscore)/(pscore * (1-pscore)) if treat == 1
gen te = re78*weight if treat == 1
egen at = sum(re78 * (treat - pscore)/(1-pscore))
count if treat == 1
gen att = at/r(N)
psc ex5_7_att att[1]

* 5.8 teffects ipw on the trimmed sample (teffects_ipw.do, dw.do)
use "`main'", clear
gen re78_scaled = re78/10000
cap n teffects ipw (re78_scaled) (treat age agesq agecube educ edusq marr nodegree black hisp re74 re75 u74 u75 interaction1, logit), osample(overlap)
* In Stata 18 the first call stops before it creates -overlap- (3 observations
* are completely determined), so the book's -keep if overlap==0- is guarded.
cap keep if overlap == 0
cap drop overlap
cap n teffects ipw (re78_scaled) (treat age agesq agecube educ edusq marr nodegree black hisp re74 re75 u74 u75 interaction1, logit), osample(overlap)
cap drop overlap
drop if pscore <= 0.1
drop if pscore >= 0.9
teffects ipw (re78_scaled) (treat age agesq agecube educ edusq marr nodegree black hisp re74 re75 u74 u75 interaction1, logit), osample(overlap) atet
psc ex5_8_att _b[ATET:r1vs0.treat]
psc ex5_8_att_se _se[ATET:r1vs0.treat]
count
psc ex5_8_n r(N)

* 5.9 Nearest-neighbour matching on the propensity score (teffects_nn.do, dw.do)
use "`main'", clear
teffects psmatch (re78) (treat age agesq agecube educ edusq marr nodegree black hisp re74 re75 u74 u75 interaction1, logit), atet gen(pstub_cps) nn(5)
psc ex5_9_att_nn5 _b[ATET:r1vs0.treat]
psc ex5_9_att_nn5_se _se[ATET:r1vs0.treat]
teffects psmatch (re78) (treat age agesq agecube educ edusq marr nodegree black hisp re74 re75 u74 u75 interaction1, logit), atet nn(3)
psc ex5_9_att_nn3 _b[ATET:r1vs0.treat]
psc ex5_9_att_nn3_se _se[ATET:r1vs0.treat]

* 5.10 Coarsened exact matching (cem.do)
use "`main'", clear
capture which cem
if _rc ssc install cem, replace
cem age (10 20 30 40 60) age agesq agecube educ edusq marr nodegree black hisp re74 re75 u74 u75 interaction1, treatment(treat)
reg re78 treat [iweight=cem_weights], robust
pex ex5_10_cem

parity_close
