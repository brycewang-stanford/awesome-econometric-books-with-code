* Gertler et al., Impact Evaluation in Practice (2nd ed.), Chapter 4 (ch04.do).
* Randomized assignment: Examples 1-4 of the World Bank do-file and the
* balance table of Beiser-McGrath's 03_randomised-assignment.R (HC2).
clear all
do iep_setup.do
parity_open ch04

use "$data", clear
keep if eligible==1

* Table 4.1: baseline balance (R: lm_robust without clusters = HC2)
foreach v of global X {
    regress `v' treatment_locality if round==0, vce(hc2)
    pex ex4_1_bal_`v'
}

* Example 1 (follow-up) and Example 2 (baseline)
regress health_expenditures treatment_locality if round==1, cl(locality_identifier)
pex ex4_2_follow
regress health_expenditures treatment_locality if round==0, cl(locality_identifier)
pex ex4_2_base

* Example 3: balance in a baseline covariate
regress age_hh treatment_locality if round==0, cl(locality_identifier)
pex ex4_3_age

* Example 4: with and without controls
regress health_expenditures treatment_locality if round==1, cl(locality_identifier)
pex ex4_4_nocov
regress health_expenditures treatment_locality $X if round==1, cl(locality_identifier)
pex ex4_4_cov

parity_close
