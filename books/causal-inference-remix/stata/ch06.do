* Cunningham, Causal Inference: The Remix (2026), Chapter 6 -- Stata reference run.
* The book's hansen1.do and hansen2.do plus the export lines; the cmogram
* pictures are left out (no numbers to compare).
* Packages: rddensity, lpdensity (net install from the rdpackages / nppackages repositories).
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
if "$remix" == "" global remix "~/.cache/remix-data"
capture which rddensity
if _rc net install rddensity, from(https://raw.githubusercontent.com/rdpackages/rddensity/master/stata) replace
capture which lpdensity
if _rc net install lpdensity, from(https://raw.githubusercontent.com/nppackages/lpdensity/master/stata) replace
parity_open ch06

* 6.6 Manipulation test (hansen1.do)
use "$remix/hansen_dwi.dta", clear
rddensity bac1, c(0.08)
pnum sec6_6_density T e(T_q) p e(pv_q)

* 6.6 Covariate balance (hansen2.do)
gen     dui = 0
replace dui = 1 if bac1>=0.08 & bac1~=.
ren bac1 bac1_orig
gen bac1=bac1_orig-0.08
foreach y in male white aged acc {
    reg `y' dui##c.bac1 if bac1_orig>=0.03 & bac1_orig<=0.13, robust
    pex sec6_6_bal_`y'
}

parity_close
