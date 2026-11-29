* The Effect (2e), Chapter 18: difference-in-differences -- Stata reference
* run of the chapter's code (graph left out). Needs reghdfe.
clear all
do effect_setup.do
parity_open ch18

use "$fx/organ_donations.dta", clear
generate Treated = state == "California" & inlist(quarter, "Q32011", "Q42011", "Q12012")
reghdfe rate Treated, a(state quarter) vce(cluster state)
pex ex18_1_twfe

preserve
keep if quarter_num <= 3
generate FakeTreat1 = state == "California" & inlist(quarter, "Q12011", "Q22011")
generate FakeTreat2 = state == "California" & quarter == "Q22011"
reghdfe rate FakeTreat1, a(state quarter) vce(cluster state)
pex ex18_2_fake1
reghdfe rate FakeTreat2, a(state quarter) vce(cluster state)
pex ex18_3_fake2
restore

generate California = state == "California"
reghdfe rate California##ib3.quarter_num, a(state quarter_num) vce(cluster state)
foreach i in 1 2 4 5 6 {
    file write pfile "ex18_4_eventstudy,q`i'," %21.0g (_b[1.California#`i'.quarter_num]) "," ///
        %21.0g (_se[1.California#`i'.quarter_num]) _n
}
parity_close
