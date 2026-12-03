* Békés and Kézdi, Chapter 19 -- a framework for causal analysis (ch19.do).
* After the authors' ch19-food-health.do; the regressions of the fitted
* lines with HC1 standard errors, as in their ch19-food-health.R table.
clear all
do bk_setup.do
parity_open ch19

use "$bk/food-health.dta", clear
generate fv= veggies_n_fruits_gr
generate bp = blood_pressure
pstat ex19_1_fv_all fv, stats(N mean sd min p50 p99 max)
generate exerc = paq655 if paq655 <=7
replace exerc =0  if paq650==2
generate pchips = gr_potato_chips
keep if age>=30 & age<60
drop if fv>3200
drop if bp==.
ptab ex19_1_exerc exerc
quietly count if exerc==.
pnum ex19_1_exerc n_missing r(N)
foreach v in bp fv {
    quietly summarize `v', detail
    pnum ex19_1_desc mean_`v' r(mean) p50_`v' r(p50) sd_`v' r(sd) min_`v' r(min) max_`v' r(max) N_`v' r(N)
}
generate lninc=ln(hh_income_percap)
regress bp fv, robust
pex ex19_2_bp_fv
regress fv lninc, robust
pex ex19_2_fv_lninc
regress fv exerc, robust
pex ex19_2_fv_exerc
regress fv pchips, robust
pex ex19_2_fv_pchips

parity_close
