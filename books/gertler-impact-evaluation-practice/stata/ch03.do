* Gertler et al., Impact Evaluation in Practice (2nd ed.), Chapter 3 (ch03.do).
* Tables 3.1-3.2 of Beiser-McGrath's R walk-through (02_causal-inference-and-
* counterfactuals.R): estimatr's CR2 = Stata 18's vce(hc2 clustvar).
clear all
do iep_setup.do
parity_open ch03

use "$data", clear
* Table 3.1: before-after, enrolled households in treatment villages
regress health_expenditures round if treatment_locality==1 & enrolled==1, vce(hc2 locality_identifier)
pex ex3_1_a
regress health_expenditures round $X if treatment_locality==1 & enrolled==1, vce(hc2 locality_identifier)
pex ex3_1_b

* Table 3.2: enrolled vs non-enrolled at follow-up, treatment villages
regress health_expenditures enrolled if treatment_locality==1 & round==1, vce(hc2 locality_identifier)
pex ex3_2_a
regress health_expenditures enrolled $X if treatment_locality==1 & round==1, vce(hc2 locality_identifier)
pex ex3_2_b

parity_close
