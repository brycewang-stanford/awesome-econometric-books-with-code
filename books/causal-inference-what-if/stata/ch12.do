* What If, Chapter 12 (programs 12.1-12.7 and fine point 12.2): IP weighting
* and marginal structural models -- Stata reference run of chapter12.do.
clear all
do wif_setup.do
parity_open ch12

use "$wif/nhefs.dta", clear
drop if wt82 == .
* Program 12.1  Table 12.1: means by smoking cessation
forvalues a = 0/1 {
    qui summarize age if qsmk == `a'
    psc ex12_1_age_a`a' r(mean)
    qui summarize wt71 if qsmk == `a'
    psc ex12_1_wt71_a`a' r(mean)
    qui summarize smokeintensity if qsmk == `a'
    psc ex12_1_cigs_a`a' r(mean)
    qui summarize smokeyrs if qsmk == `a'
    psc ex12_1_smkyrs_a`a' r(mean)
    foreach pair in "male sex==0" "white race==0" "university education==5" "noexer exercise==2" "inactive active==2" {
        gettoken nm cond : pair
        tempvar v
        gen double `v' = 100*(`cond')
        qui summarize `v' if qsmk == `a'
        psc ex12_1_`nm'_a`a' r(mean)
        drop `v'
    }
}

* Program 12.2  IP weights
global X sex race c.age##c.age ib(last).education c.smokeintensity##c.smokeintensity ///
    c.smokeyrs##c.smokeyrs ib(last).exercise ib(last).active c.wt71##c.wt71
logit qsmk $X
pex ex12_2_logit
predict p_qsmk, pr
gen w = .
replace w = 1/p_qsmk if qsmk == 1
replace w = 1/(1-p_qsmk) if qsmk == 0
psum ex12_2_w w
regress wt82_71 qsmk [pweight=w], cluster(seqn)
pex ex12_2_msm
psc ex12_2_ate _b[qsmk]

* Program 12.3  Stabilized weights
qui logit qsmk $X
predict pd_qsmk, pr
logit qsmk
predict pn_qsmk, pr
gen sw_a = .
replace sw_a = pn_qsmk/pd_qsmk if qsmk == 1
replace sw_a = (1-pn_qsmk)/(1-pd_qsmk) if qsmk == 0
psum ex12_3_sw sw_a
regress wt82_71 qsmk [pweight=sw_a], cluster(seqn)
pex ex12_3_msm

* Fine point 12.2  Positivity: counts by age (white women)
qui levelsof age if race == 0 & sex == 1, local(ages)
foreach a of local ages {
    qui count if race == 0 & sex == 1 & age == `a' & qsmk == 0
    local n0 = r(N)
    qui count if race == 0 & sex == 1 & age == `a' & qsmk == 1
    psc ex12_3_fp_`a'_0 `n0'
    psc ex12_3_fp_`a'_1 r(N)
}

* Program 12.4  Continuous treatment: change in smoking intensity
drop sw_a
keep if smokeintensity <= 25
regress smkintensity82_71 $X
qui predict p_den
gen dens_den = normalden(smkintensity82_71, p_den, e(rmse))
qui regress smkintensity82_71
qui predict p_num
gen dens_num = normalden(smkintensity82_71, p_num, e(rmse))
gen sw_a = dens_num/dens_den
psum ex12_4_sw sw_a
regress wt82_71 c.smkintensity82_71##c.smkintensity82_71 [pweight=sw_a], cluster(seqn)
pex ex12_4_msm
lincom _b[_cons]
plc ex12_4_none
lincom _b[_cons] + 20*_b[smkintensity82_71] + 400*_b[c.smkintensity82_71#c.smkintensity82_71]
plc ex12_4_plus20

* Program 12.5  Marginal structural logistic model
use "$wif/nhefs.dta", clear
drop if wt82 == .
qui logit qsmk $X
predict pd_qsmk, pr
qui logit qsmk
predict pn_qsmk, pr
gen sw_a = .
replace sw_a = pn_qsmk/pd_qsmk if qsmk == 1
replace sw_a = (1-pn_qsmk)/(1-pd_qsmk) if qsmk == 0
logistic death qsmk [pweight=sw_a], cluster(seqn)
pex ex12_5_msm
matrix t = r(table)
file write pfile "ex12_5_or,qsmk," %21.0g (t[1,1]) "," %21.0g (t[2,1]) _n

* Program 12.6  Effect modification by sex
drop pd_qsmk pn_qsmk sw_a
qui logit qsmk $X
predict pd_qsmk, pr
logit qsmk sex
pex ex12_6_num
predict pn_qsmk, pr
gen sw_a = .
replace sw_a = pn_qsmk/pd_qsmk if qsmk == 1
replace sw_a = (1-pn_qsmk)/(1-pd_qsmk) if qsmk == 0
psum ex12_6_sw sw_a
regress wt82_71 qsmk##sex [pw=sw_a], cluster(seqn)
pex ex12_6_msm

* Program 12.7  Censoring weights
use "$wif/nhefs.dta", clear
gen byte cens = (wt82 == .)
forvalues a = 0/1 {
    forvalues c = 0/1 {
        qui count if cens == `c' & qsmk == `a'
        local n = r(N)
        qui count if qsmk == `a'
        psc ex12_7_tab_c`c'_a`a' 100*`n'/r(N)
    }
    qui summarize wt71 if cens == `a'
    psc ex12_7_wt71_c`a' r(mean)
}
qui logit qsmk $X
predict pd_qsmk, pr
qui logit qsmk
predict pn_qsmk, pr
logit cens qsmk $X
pex ex12_7_censmodel
predict pd_cens, pr
logit cens qsmk
pex ex12_7_censnum
predict pn_cens, pr
gen sw_a = .
replace sw_a = pn_qsmk/pd_qsmk if qsmk == 1
replace sw_a = (1-pn_qsmk)/(1-pd_qsmk) if qsmk == 0
gen sw_c = .
replace sw_c = (1-pn_cens)/(1-pd_cens) if cens == 0
gen sw = sw_a*sw_c
psum ex12_7_sw sw
regress wt82_71 qsmk [pw=sw], cluster(seqn)
pex ex12_7_msm

parity_close
