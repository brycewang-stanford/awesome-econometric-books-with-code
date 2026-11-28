* Cunningham, Causal Inference: The Mixtape (2021), Chapter 6 -- Stata reference run.
* The book's code (lmb_1.do ... lmb_10.do; hansen1.do, hansen2.do) plus the export lines.
* rdd_simulate1.do ... rdd_simulate4.do are simulations (Stata's random numbers),
* redrawn with NumPy in the notebook; rdd_overtime.do plots a count of RDD papers
* from a spreadsheet the book does not distribute.
* Packages: rdrobust, rddensity, lpdensity (net install from the rdpackages / nppackages
* repositories, see below).
version 18
clear
set more off
adopath + "../../../tools/stata"
if "$mixtape" == "" global mixtape "https://github.com/scunning1975/mixtape/raw/master"
capture which rdrobust
if _rc net install rdrobust, from(https://raw.githubusercontent.com/rdpackages/rdrobust/master/stata) replace
capture which rddensity
if _rc net install rddensity, from(https://raw.githubusercontent.com/rdpackages/rddensity/master/stata) replace
capture which lpdensity
if _rc net install lpdensity, from(https://raw.githubusercontent.com/nppackages/lpdensity/master/stata) replace
parity_open ch06

* 6.1 Lee, Moretti and Butler (2004), Table 1 (lmb_1.do)
use "$mixtape/lmb-data.dta", clear
reg score lagdemocrat    if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
pex ex6_1_score_lag
reg score democrat       if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
pex ex6_1_score_dem
reg democrat lagdemocrat if lagdemvoteshare>.48 & lagdemvoteshare<.52, cluster(id)
pex ex6_1_dem_lag

* 6.2 Full sample (lmb_2.do)
reg score lagdemocrat, cluster(id)
pex ex6_2_score_lag
reg score democrat, cluster(id)
pex ex6_2_score_dem
reg democrat lagdemocrat, cluster(id)
pex ex6_2_dem_lag

* 6.3 Controlling for the running variable (lmb_3.do)
gen demvoteshare_c = demvoteshare - 0.5
reg score lagdemocrat demvoteshare_c, cluster(id)
pex ex6_3_score_lag
reg score democrat demvoteshare_c, cluster(id)
pex ex6_3_score_dem
reg democrat lagdemocrat demvoteshare_c, cluster(id)
pex ex6_3_dem_lag

* 6.4 Different slopes on each side (lmb_4.do)
xi: reg score i.lagdemocrat*demvoteshare_c, cluster(id)
pex ex6_4_score_lag
xi: reg score i.democrat*demvoteshare_c, cluster(id)
pex ex6_4_score_dem
xi: reg democrat i.lagdemocrat*demvoteshare_c, cluster(id)
pex ex6_4_dem_lag

* 6.5 Quadratic on each side (lmb_5.do)
gen demvoteshare_sq = demvoteshare_c^2
xi: reg score lagdemocrat##c.(demvoteshare_c demvoteshare_sq), cluster(id)
pex ex6_5_score_lag
xi: reg score democrat##c.(demvoteshare_c demvoteshare_sq), cluster(id)
pex ex6_5_score_dem
xi: reg democrat lagdemocrat##c.(demvoteshare_c demvoteshare_sq), cluster(id)
pex ex6_5_dem_lag

* 6.6 Quadratic within 5 points of the cutoff (lmb_6.do)
xi: reg score lagdemocrat##c.(demvoteshare_c demvoteshare_sq) if lagdemvoteshare>.45 & lagdemvoteshare<.55, cluster(id)
pex ex6_6_score_lag
xi: reg score democrat##c.(demvoteshare_c demvoteshare_sq) if lagdemvoteshare>.45 & lagdemvoteshare<.55, cluster(id)
pex ex6_6_score_dem
xi: reg democrat lagdemocrat##c.(demvoteshare_c demvoteshare_sq) if lagdemvoteshare>.45 & lagdemvoteshare<.55, cluster(id)
pex ex6_6_dem_lag

* 6.7-6.8 cmogram / lpoly pictures (lmb_7.do, lmb_8.do): figures only, no parity.

* 6.9 Local polynomial RD with robust bias-corrected inference (lmb_9.do)
rdrobust score demvoteshare, c(0.5)
psc ex6_9_tau e(tau_cl)
psc ex6_9_tau_se e(se_tau_cl)
psc ex6_9_tau_bc e(tau_bc)
psc ex6_9_tau_rb_se e(se_tau_rb)
psc ex6_9_h e(h_l)
psc ex6_9_b e(b_l)

* 6.10 Density test (lmb_10.do)
rddensity demvoteshare, c(0.5)
psc ex6_10_t e(T_q)
psc ex6_10_p e(pv_q)

* 6.11 Hansen (2015): manipulation of the BAC running variable (hansen1.do)
use "$mixtape/hansen_dwi.dta", clear
rddensity bac1, c(0.08)
psc ex6_11_t e(T_q)
psc ex6_11_p e(pv_q)

* 6.12 Covariate balance at the 0.08 threshold (hansen2.do)
gen     dui = 0
replace dui = 1 if bac1 >= 0.08 & bac1 ~= .
ren bac1 bac1_orig
gen bac1 = bac1_orig - 0.08
foreach y in male white aged acc {
    reg `y' dui##c.bac1 if bac1_orig >= 0.03 & bac1_orig <= 0.13, robust
    pex ex6_12_`y'
}

parity_close
