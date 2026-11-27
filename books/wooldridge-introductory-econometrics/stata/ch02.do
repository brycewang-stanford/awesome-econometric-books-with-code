* Wooldridge, Introductory Econometrics (7e), Chapter 2 -- Stata reference run.
* Run from this folder: the results go to ../parity/stata_results/ch02.csv
version 18
clear all
set more off
adopath + "../../../tools/stata"
parity_open ch02

* Example 2.3
bcuse ceosal1, clear nodesc
regress salary roe
pex ex2_3
psc ex2_8_r2 e(r2)

* Example 2.4
bcuse wage1, clear nodesc
regress wage educ
pex ex2_4

* Example 2.5
bcuse vote1, clear nodesc
regress voteA shareA
pex ex2_5
psc ex2_9_r2 e(r2)

* Example 2.10
bcuse wage1, clear nodesc
regress lwage educ
pex ex2_10

* Example 2.11
bcuse ceosal1, clear nodesc
regress lsalary lsales
pex ex2_11

* Example 2.12
bcuse meap93, clear nodesc
regress math10 lnchprg
pex ex2_12

* Example 2.14
bcuse jtrain2, clear nodesc
regress re78 train
pex ex2_14

* Section 2.6: regression through the origin
bcuse ceosal1, clear nodesc
regress salary roe, noconstant
pex sec2_6_origin

parity_close
