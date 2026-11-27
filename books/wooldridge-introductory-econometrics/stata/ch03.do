* Wooldridge, Introductory Econometrics (7e), Chapter 3 -- Stata reference run.
* Run from this folder: the results go to ../parity/stata_results/ch03.csv
version 18
clear all
set more off
adopath + "../../../tools/stata"
parity_open ch03

* Example 3.1 and 3.4
bcuse gpa1, clear nodesc
regress colGPA hsGPA ACT
pex ex3_1
psc ex3_4_r2 e(r2)
regress colGPA ACT
pex ex3_1_simple

* Section 3.3: omitted variable bias
regress hsGPA ACT
pex sec3_3_delta

* Example 3.2
bcuse wage1, clear nodesc
regress lwage educ exper tenure
pex ex3_2

* Section 3.2: partialling out
regress educ exper tenure
predict r1, residuals
regress lwage r1
pex sec3_2_fwl

* Example 3.6
regress lwage educ
pex ex3_6

* Example 3.3
bcuse 401k, clear nodesc
regress prate mrate age
pex ex3_3

* Example 3.5
bcuse crime1, clear nodesc
regress narr86 pcnv ptime86 qemp86
pex ex3_5a
regress narr86 pcnv avgsen ptime86 qemp86
pex ex3_5b
estat vif

* Example 3.7
bcuse jtrain98, clear nodesc
regress earn98 train
pex ex3_7a
regress earn98 train earn96 educ age married
pex ex3_7b

parity_close
