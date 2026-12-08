* Gertler et al., Impact Evaluation in Practice (2nd ed.), Chapter 7 (ch07.do).
* Difference-in-differences: Examples 8-11 of the World Bank do-file and
* Beiser-McGrath's 06_difference-in-differences.R (CR2).
clear all
do iep_setup.do
parity_open ch07

use "$data", clear
keep if treatment_locality==1

* Example 8
gen eligible_round = eligible*round
regress health_expenditures eligible_round round eligible, cl(locality_identifier)
pex ex7_1

* Example 9
regress health_expenditures eligible_round round eligible $X, cl(locality_identifier)
pex ex7_2

* R: round * enrolled with CR2
gen round_x_enrolled = round*enrolled
regress health_expenditures round enrolled round_x_enrolled, vce(hc2 locality_identifier)
pex ex7_5_r
regress health_expenditures round enrolled $X round_x_enrolled, vce(hc2 locality_identifier)
pex ex7_5_r_cov

* Example 10
xtset household_identifier round
gen xtenrolled = 0
replace xtenrolled = 1 if enrolled==1 & round==1
xtreg health_expenditures xtenrolled round, fe vce(cluster locality_identifier)
pex ex7_3_fe

* Example 11
keep health_expenditures treatment_locality locality_identifier enrolled household_identifier round
reshape wide health_expenditures enrolled, i(household_identifier) j(round)
gen dy = health_expenditures1 - health_expenditures0
replace enrolled0 = 0
gen dp = enrolled1 - enrolled0
regress dy dp if treatment_locality==1, cl(locality_identifier)
pex ex7_4_fd

parity_close
