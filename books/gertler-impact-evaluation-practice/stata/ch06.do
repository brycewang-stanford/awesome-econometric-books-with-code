* Gertler et al., Impact Evaluation in Practice (2nd ed.), Chapter 6 (ch06.do).
* Regression discontinuity: Example 12 of the World Bank do-file, the
* regressions of Beiser-McGrath's 05_regression-discontinuity-designs.R (HC2),
* the density test and an rdrobust estimate.
* Packages: rddensity 3.0, rdrobust 11.1.1 (SSC / net).
clear all
do iep_setup.do
parity_open ch06

use "$data", clear
keep if treatment_locality==1

* Example 12 (the do-file stores these as float; double here)
gen double poverty_index_left = poverty_index-58 if poverty_index<=58
replace poverty_index_left = 0 if poverty_index>58
gen double poverty_index_right = poverty_index-58 if poverty_index>58
replace poverty_index_right = 0 if poverty_index<=58
regress health_expenditures poverty_index_left poverty_index_right eligible if round==1
pex ex6_1

* Table 6.1 of the R walk-through
gen double pc = poverty_index - 58
gen double pc2 = pc^2
gen double pc3 = pc^3
gen double pc_x_enrolled = pc*enrolled
gen double pc2_x_enrolled = pc2*enrolled
gen double pc3_x_enrolled = pc3*enrolled
regress health_expenditures pc enrolled $X pc_x_enrolled if round==1, vce(hc2)
pex ex6_2_lin
regress health_expenditures enrolled pc pc2 pc3 $X pc_x_enrolled pc2_x_enrolled pc3_x_enrolled if round==1, vce(hc2)
pex ex6_2_cubic
regress health_expenditures enrolled pc $X pc_x_enrolled if round==1 & abs(pc)<=5, vce(hc2)
pex ex6_2_window

* density test (both rounds, as the R code)
rddensity poverty_index, c(58)
pnum ex6_3_density T e(T_q) p e(pv_q) h_l e(h_l) h_r e(h_r) f_l e(f_ql) f_r e(f_qr) se e(se_q) n_h_l e(N_h_l) n_h_r e(N_h_r)

* rdrobust (not in the book)
rdrobust health_expenditures poverty_index if round==1, c(58) fuzzy(enrolled)
pnum ex6_4_rdrobust tau_cl e(tau_cl) se_cl e(se_tau_cl) tau_bc e(tau_bc) se_rb e(se_tau_rb) h e(h_l) b e(b_l) n_h_l e(N_h_l) n_h_r e(N_h_r)

parity_close
