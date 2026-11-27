* Wooldridge, Introductory Econometrics (7e), Chapter 5 -- Stata reference run.
* Run from this folder: the results go to ../parity/stata_results/ch05.csv
version 18
clear all
set more off
adopath + "../../../tools/stata"
parity_open ch05

* Example 5.2: standard errors with the full sample and the first half
bcuse bwght, clear nodesc
regress lbwght cigs lfaminc
pex ex5_2_full
regress lbwght cigs lfaminc in 1/694
pex ex5_2_half

* Example 5.3: LM statistic for excluding avgsen and tottime
bcuse crime1, clear nodesc
regress narr86 pcnv ptime86 qemp86
pex ex5_3_restricted
predict uhat, residuals
regress uhat pcnv avgsen tottime ptime86 qemp86
pex ex5_3_aux
psc ex5_3_lm e(N)*e(r2)

regress narr86 pcnv avgsen tottime ptime86 qemp86
test avgsen tottime
psc ex5_3_f r(F)

parity_close
