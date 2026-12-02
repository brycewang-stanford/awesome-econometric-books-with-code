* Doğan and Taşpınar, Introduction to Econometrics with Python,
* Chapter 20 -- Regression with panel data (ch20.do).
clear all
do dg_setup.do
parity_open ch20

import delimited using "$dg/fatality.csv", asdouble clear
replace mrall = 1e4*mrall
psum sec20_1_summ mrall beertax jaild comserd vmiles unrate

regress mrall beertax if year == 1982
pex sec20_2_y1982
regress mrall beertax if year == 1988
pex sec20_2_y1988

preserve
sort state year
gen double Dmrall = mrall - mrall[_n-6] if state == state[_n-6]
gen double Dbeertax = beertax - beertax[_n-6] if state == state[_n-6]
keep if year == 1988
regress Dmrall Dbeertax
pex sec20_3_diff
restore

xtset state year
regress mrall i.state beertax, vce(cluster state)
pex sec20_4_lsdv_state
xtreg mrall beertax, fe vce(cluster state)
pex sec20_4_within_state

regress mrall i.year beertax, vce(cluster state)
pex sec20_5_lsdv_year
reghdfe mrall beertax, absorb(year) vce(cluster state)
pex sec20_5_within_year

regress mrall i.state i.year beertax, vce(cluster state)
pex sec20_6_lsdv_twoway
xtreg mrall beertax i.year, fe vce(cluster state)
pex sec20_6_within_twoway

xtreg mrall beertax, re vce(cluster state)
pex sec20_7_re

gen double lperinc = ln(perinc)
replace vmiles = vmiles/1e3
gen drink18 = (mlda == 18)
gen drink19 = (mlda == 19)
gen drink20 = (mlda == 20)
gen punish = (jaild == 1) | (comserd == 1)

regress mrall beertax, vce(cluster state)
pex sec20_8_m1
xtreg mrall beertax, fe vce(cluster state)
pex sec20_8_m2
xtreg mrall beertax i.year, fe vce(cluster state)
pex sec20_8_m3
xtreg mrall beertax drink18 drink19 drink20 punish vmiles i.year, fe vce(cluster state)
pex sec20_8_m5
xtreg mrall beertax mlda punish vmiles unrate lperinc i.year, fe vce(cluster state)
pex sec20_8_m6
xtreg mrall beertax drink18 drink19 drink20 punish vmiles unrate lperinc i.year ///
    if year == 1982 | year == 1988, fe vce(cluster state)
pex sec20_8_m7
xtreg mrall beertax drink18 drink19 drink20 punish vmiles unrate lperinc i.year, fe vce(cluster state)
pex sec20_8_m4
test drink18 drink19 drink20
pnum sec20_9_age F r(F) p r(p)
test unrate lperinc
pnum sec20_9_econ F r(F) p r(p)

parity_close
