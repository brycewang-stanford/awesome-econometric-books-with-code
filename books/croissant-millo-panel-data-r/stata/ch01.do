* Croissant and Millo, Panel Data Econometrics with R, Chapter 1 (ch01.do).
clear all
do cm_setup.do
parity_open ch01

use "$cm/Tileries.dta", clear
foreach v in output labor machine {
    gen l`v' = ln(`v')
}
keep if area == 2   // fayoum (factor levels: giza, fayoum)
xtset id week

* Example 1-2
xtreg loutput llabor machine, fe
pex ex1_2_within
regress loutput llabor machine
pex ex1_2_pooling

* Example 1-5
regress loutput llabor lmachine
pex ex1_5_ols
test llabor + lmachine = 1
psc ex1_5_lht r(F)
regress loutput llabor lmachine, vce(hc3)
test llabor + lmachine = 1
psc ex1_5_lht_hc3 r(F)

* Example 1-6
xtreg loutput llabor lmachine, fe
pex ex1_6_within
xtreg loutput llabor lmachine, fe vce(cluster id)
pex ex1_6_within_cl
test llabor + lmachine = 1
local c = e(N_clust)/(e(N_clust)-1)*(e(N)-1)/(e(N)-colsof(e(b)))
pnum ex1_6_lht F r(F) chi2_hc0 r(F)*`c'
parity_close
