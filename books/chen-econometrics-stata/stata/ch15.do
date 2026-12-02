* 陈强《计量经济学及Stata应用》第2版, Chapter 15: Matching estimators
* (Chapter_15.do, section 15.6): the NSW job training data of Dehejia and Wahba,
* the experimental sample, then the treated units with the CPS comparison group.
* teoverlap, tebalance box/density, hist, twoway and list are graphs or
* listings and are left out.
clear all
do cq_setup.do
parity_open ch15

global cov age education black hispanic married nodegree re74 re75

* 15.6 Experimental data
use "$cq/nsw_dw.dta", clear
forvalues g = 0/1 {
    preserve
    keep if treat == `g'
    psum sec15_6_sum_t`g' age education black hispanic married nodegree re74 re75 re78
    restore
}
tabstat $cov, by(treat) save
forvalues g = 1/2 {
    matrix S = r(Stat`g')
    local j = 0
    foreach v of global cov {
        local ++j
        pnum sec15_6_tab_exp`g' `v' S[1,`j']
    }
}
matrix S = r(StatTotal)
local j = 0
foreach v of global cov {
    local ++j
    pnum sec15_6_tab_exp_all `v' S[1,`j']
}
tabstat $cov, by(treat) stat(mean sd) nototal save
forvalues g = 1/2 {
    matrix S = r(Stat`g')
    local j = 0
    foreach v of global cov {
        local ++j
        pnum sec15_6_tabsd_exp`g' `v' S[2,`j']
    }
}
logit treat $cov, r nolog
pex sec15_6_logit_exp

reg re78 treat, r
pex sec15_6_ols_exp
reg re78 treat $cov, r
pex sec15_6_olsx_exp

* 15.6 Composite data: experimental treated units and CPS comparison group
drop if treat == 0
append using "$cq/cps_controls.dta"
tabstat $cov, by(treat) nototal save
forvalues g = 1/2 {
    matrix S = r(Stat`g')
    local j = 0
    foreach v of global cov {
        local ++j
        pnum sec15_6_tab_cps`g' `v' S[1,`j']
    }
}

reg re78 treat, r
pex sec15_6_ols_cps
reg re78 treat $cov, r
pex sec15_6_olsx_cps

* One-to-one matching for the ATT
teffects psmatch (re78) (treat $cov), atet
pnum sec15_6_psm1 att _b[ATET:r1vs0.treat] se _se[ATET:r1vs0.treat] N e(N)

* One-to-four matching
teffects psmatch (re78) (treat $cov), atet nn(4) gen(match)
pnum sec15_6_psm4 att _b[ATET:r1vs0.treat] se _se[ATET:r1vs0.treat] N e(N)
predict pscore, ps tlevel(1)
sum pscore
pnum sec15_6_pscore mean r(mean) sd r(sd) min r(min) max r(max) N r(N)
psc sec15_6_caliper 0.25*r(sd)

* Caliper matching: observations without 4 matches within 0.0135 are flagged
* in outside (teffects stops with r(459)), then dropped
capture noisily teffects psmatch (re78) (treat $cov), atet nn(4) caliper(0.0135) osample(outside)
psc sec15_6_caliper_rc _rc
count if outside == 1
pnum sec15_6_outside n r(N)
count if outside == 1 & treat == 1
pnum sec15_6_outside_treated n r(N)
teffects psmatch (re78) (treat $cov) if outside == 0, atet nn(4)
pnum sec15_6_psm4_cal att _b[ATET:r1vs0.treat] se _se[ATET:r1vs0.treat] N e(N)

* Balance after one-to-four matching
qui teffects psmatch (re78) (treat $cov), atet nn(4)
tebalance summarize
matrix T = r(table)
local j = 0
foreach v of global cov {
    local ++j
    pnum sec15_6_tebalance sd_raw_`v' T[`j',1] sd_m_`v' T[`j',2] vr_raw_`v' T[`j',3] vr_m_`v' T[`j',4]
}
matrix Z = r(size)
* r(size): rows number of observations, treated observations; columns raw, matched
pnum sec15_6_tebalance_size n_raw Z[1,1] n_matched Z[1,2] t_raw Z[2,1] t_matched Z[2,2]

* Propensity score of the first match of each treated unit
gen pscore_match = pscore[match1]
sum pscore if treat == 1
pnum sec15_6_pscore_t mean r(mean) sd r(sd) min r(min) max r(max) N r(N)
sum pscore_match if treat == 1
pnum sec15_6_pscore_match mean r(mean) sd r(sd) min r(min) max r(max) N r(N)

parity_close
