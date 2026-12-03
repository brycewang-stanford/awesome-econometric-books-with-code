* Croissant, Microeconometrics with R, Chapter 9 (ch09.do).
clear all
do mx_setup.do
parity_open ch09

use "$mx/agglo_growth.dta", clear
keep if substr(fips, 1, 2) == "22"
gen lpop = log(pop)
gen lpop2 = lpop^2
regress pop_gr lpop lpop2
pex sec9_2_louisiana
scalar lpops = -_b[lpop]/2/_b[lpop2]
pnum sec9_2_minimum lpops lpops pops exp(lpops)

use "$mx/sp_solow.dta", clear
rename saving i
gen v = labgwth + 0.05
gen lgdp95 = log(gdp95)
gen li = log(i)
gen lv = log(v)
gen liv = log(i/v)
regress lgdp95 li lv
pex sec9_3_solow
regress lgdp95 liv lv
pex sec9_3_solow_repar
regress lgdp95 liv
pex sec9_3_solow_constr
pnum sec9_3_kappa kappa _b[liv]/(1+_b[liv])

parity_close
