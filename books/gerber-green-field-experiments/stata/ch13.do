* Gerber and Green, Field Experiments, Chapter 13 (ch13.do).
clear all
do gg_setup.do
parity_open ch13

use "$data/Titiunik_WorkingPaper_2010.dta", clear
keep if year == 2003
* value labels: 0 = "4 years", 1 = "2 years"; Z = 1 is a four-year term
gen z = 1 - dshort_term

* Box 13.1
quietly summarize bills_intro if z == 0
local n0 = r(N)
local m0 = r(mean)
local s0 = r(sd)
quietly summarize bills_intro if z == 1
pnum ex13_1_dim n0 `n0' mean0 `m0' sd0 `s0' n1 r(N) mean1 r(mean) sd1 r(sd) diff r(mean)-`m0'

* Box 13.2
regress bills_intro z
pex ex13_2_reg
regress bills_intro z party usrepvotesh_dem votesh_incumb
pex ex13_2_regx
quietly regress bills_intro party usrepvotesh_dem votesh_incumb
predict double ry, resid
quietly regress z party usrepvotesh_dem votesh_incumb
predict double rz, resid
regress ry rz, noconstant
pex ex13_2_avplot

parity_close
