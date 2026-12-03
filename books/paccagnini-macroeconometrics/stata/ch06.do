* Paccagnini, Macroeconometrics, Chapter 6 -- Table 6.1 of
* chapter6_dsge_companion.py (HP-filter business-cycle statistics)
clear all
do pa_setup.do
parity_open ch06

import delimited using "$pa/qd.csv", clear asdouble
keep if inrange(row, 5, 244)
tsset q, quarterly
generate double gdp = 100*ln(gdpc1)
generate double cons = 100*ln(pcndx + pcesvx)
generate double inv = 100*ln(gpdic1)
generate double hours = 100*ln(hoanbs)
generate double prod = 100*ln(ophnfb)
generate double wage = 100*ln(comprnfb)
local S gdp cons inv hours prod wage
foreach x of local S {
    tsfilter hp c_`x' = `x', smooth(1600)
}
quietly summarize c_gdp
scalar sdg = r(sd)
foreach x of local S {
    quietly summarize c_`x'
    scalar sd = r(sd)
    quietly correlate c_`x' c_gdp
    if "`x'" == "gdp" pnum ex6_1_table sd_`x' sd
    else pnum ex6_1_table sd_`x' sd rel_`x' sd/sdg corr_gdp_`x' r(rho)
}
quietly correlate c_gdp L.c_gdp
scalar ac1 = r(rho)
quietly correlate c_gdp L4.c_gdp
pnum ex6_1_gdp_ac ac1 ac1 ac4 r(rho)
parity_close
