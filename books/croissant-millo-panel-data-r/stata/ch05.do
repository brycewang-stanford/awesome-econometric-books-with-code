* Croissant and Millo, Panel Data Econometrics with R, Chapter 5 (ch05.do).
clear all
do cm_setup.do
parity_open ch05

use "$cm/RDSpillovers.dta", clear
xtset id year
xtreg lny lnl lnk lnrd, re
scalar s2u = e(sigma_u)^2
scalar s2e = e(sigma_e)^2
bysort id: gen Ti = _N
gen th = 1 - sqrt(s2e/(s2e + Ti*s2u))
bysort id: egen my = mean(lny)
gen y = lny - th*my
gen c = 1 - th
foreach v in lnl lnk lnrd {
    bysort id: egen m_`v' = mean(`v')
    gen q_`v' = `v' - th*m_`v'
    gen w_`v' = `v' - m_`v'
}
regress y c q_lnl q_lnk q_lnrd w_lnl w_lnk w_lnrd, noconstant
pex ex5_10_aux
test w_lnl w_lnk w_lnrd
pnum ex5_10_aux_test chi2 r(F)*3
regress y c q_lnl q_lnk q_lnrd w_lnl w_lnk w_lnrd, noconstant vce(cluster id)
test w_lnl w_lnk w_lnrd
pnum ex5_10_aux_robust chi2 r(F)*3
xtreg lny lnl lnk lnrd, re vce(cluster id)
xtoverid
pnum ex5_10_xtoverid chi2 r(j)
parity_close
