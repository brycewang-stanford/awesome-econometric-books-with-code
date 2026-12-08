* Murnane and Willett, Methods Matter, Chapter 7 (UCLA's page: original/stata/ch07.txt).
clear all
do mw_setup.do
parity_open ch07

capture program drop pre
program define pre
    * coefficients (pex) and the variance components of the last xtreg, re
    args id
    pex `id'
    pnum `id'_var sigma_u e(sigma_u) sigma_e e(sigma_e) rho_u e(rho)
end

use "$dd/ch7_sfa.dta", clear
pdetail ex7_1_sum wattack
pdetail ex7_1_sum0 wattack if sfa == 0
pdetail ex7_1_sum1 wattack if sfa == 1
* table schid, contents(mean wattack sd wattack min wattack max wattack freq)
levelsof schid, local(schools)
foreach s of local schools {
    quietly summarize wattack if schid == `s'
    pnum ex7_1_schools m`s' r(mean) sd`s' r(sd) min`s' r(min) max`s' r(max) n`s' r(N)
}

xtset schid
xtreg wattack, re
pre ex7_2
xtreg wattack sfa, re
pre ex7_3
xtreg wattack sfa sch_ppvt, re
pre ex7_4
bysort schid: egen schavgppvt = mean(ppvt)
xtreg wattack sfa schavgppvt, re
pre ex7_5
quietly summarize ppvt
psc ex7_6_mean r(mean)
gen ppvt_devgm = ppvt-90.4006
xtreg wattack sfa ppvt_devgm, re
pre ex7_6
gen ppvt_devsm = ppvt-schavgppvt
gen schavgppvt_devgm = schavgppvt-90.4006
xtreg wattack sfa ppvt_devsm schavgppvt_devgm, re
pre ex7_7
xtreg wattack sfa schavgppvt_devgm, re
pre ex7_8

parity_close
