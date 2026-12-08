* Gertler et al., Impact Evaluation in Practice (2nd ed.), Chapter 15 (ch15.do).
* Power calculations: Examples 14-16 of the World Bank do-file and
* Beiser-McGrath's 08_design-and-sampling.R. sampsi still runs in Stata 18;
* iclassr (sg65) and sampclus (sxd4) are replaced by loneway and
* power twomeans, cluster.
clear all
do iep_setup.do
parity_open ch15

use "$data", clear
drop if eligible==0
keep if round==1 & treatment_locality==1

* Example 14: mean and SD
summarize health_expenditures
local m1 = r(mean)
local sd = r(sd)
local mh = r(mean)
summarize hospital
local mp = r(mean)
local sp = r(sd)
pnum ex15_1_stats mean_health `m1' sd_health `sd' mean_hosp `mp' sd_hosp `sp'

* t-test sample sizes per group (R: pwr.t.test)
local terms
foreach pw in 0.8 0.9 {
    local p = round(100*`pw')
    forvalues k = 1/3 {
        quietly power twomeans `m1' `=`m1'-`k'', sd(`sd') power(`pw')
        local terms `terms' n1_d`k'_p`p' `=r(N1)'
        quietly power twomeans `m1' `=`m1'-`k'', sd(`sd') power(`pw') nfractional
        local terms `terms' n1frac_d`k'_p`p' `=r(N1)'
    }
}
pnum ex15_2_health `terms'
local terms
foreach pw in 0.8 0.9 {
    local p = round(100*`pw')
    forvalues k = 1/3 {
        quietly power twomeans `mp' `=`mp'+`k'/100', sd(`sp') power(`pw')
        local n1 = r(N1)
        quietly power twomeans `mp' `=`mp'+`k'/100', sd(`sp') power(`pw') nfractional
        local terms `terms' n1_pp`k'_p`p' `n1' n1frac_pp`k'_p`p' `=r(N1)'
    }
}
pnum ex15_3_hosp `terms'

* the do-file's sampsi (normal approximation); fractional sizes from
* power twomeans, knownsds
local terms
forvalues k = 1/3 {
    quietly sampsi `m1' `=`m1'-`k'', p(0.8) r(1) sd1(`sd') sd2(`sd')
    local n1 = r(N_1)
    quietly power twomeans `m1' `=`m1'-`k'', sd(`sd') power(0.8) knownsds nfractional
    local terms `terms' n1frac_d`k' `=r(N1)' n1_d`k' `n1'
}
pnum ex15_2_sampsi `terms'

* Example 15: intra-cluster correlation (iclassr's ANOVA estimate = loneway)
loneway health_expenditures locality_identifier
pnum ex15_4_icc icc r(rho) se r(se) lb r(lb) ub r(ub)
local rho = r(rho)

* Examples 15-16: households per cluster (sampclus / crtpwr.2mean)
local terms
forvalues k = 1/3 {
    quietly power twomeans `m1' `=`m1'-`k'', sd(`sd') power(0.8) cluster k1(50) k2(50) rho(`rho') nfractional
    local mf = r(M1)
    quietly power twomeans `m1' `=`m1'-`k'', sd(`sd') power(0.8) cluster k1(50) k2(50) rho(`rho')
    local terms `terms' mfrac_d`k' `mf' m_d`k' `=r(M1)'
}
foreach kk in 15 29 45 60 {
    quietly power twomeans `m1' `=`m1'-2', sd(`sd') power(0.8) cluster k1(`kk') k2(`kk') rho(`rho') nfractional
    local mf = r(M1)
    quietly power twomeans `m1' `=`m1'-2', sd(`sd') power(0.8) cluster k1(`kk') k2(`kk') rho(`rho')
    local terms `terms' mfrac_k`kk' `mf' m_k`kk' `=r(M1)'
}
pnum ex15_5_clus `terms'

parity_close
