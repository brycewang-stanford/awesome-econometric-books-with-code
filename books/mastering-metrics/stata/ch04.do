* Angrist and Pischke, Mastering 'Metrics (2014), Chapter 4 -- Stata reference run.
* The book's code (master_cd_rd.do) plus the export lines; outreg2 output is
* replaced by pex. Run `python mm_data.py` first.
version 18
clear all
set more off
adopath + "../../../tools/stata"
if "$mm" == "" {
    local cache : env MM_CACHE
    if "`cache'" == "" local cache "`: env HOME'/.cache/mastering-metrics-data"
    global mm "`cache'"
}
parity_open ch04

use "$mm/AEJfigs.dta", clear
gen age = agecell - 21
gen over21 = agecell >= 21
gen age2 = age^2
gen over_age = over21*age
gen over_age2 = over21*age2

* Figures 4.2 and 4.4: linear and quadratic fits, common and separate slopes
reg all age over21
pex ex4_2_lin
reg all age over21 over_age
pex ex4_2_lin_inter
reg all age age2 over21
pex ex4_4_quad
reg all age age2 over21 over_age over_age2
pex ex4_4_quad_inter

* Figure 4.5: motor vehicle accidents and internal causes
reg mva age over21
pex ex4_5_mva_lin
reg mva age age2 over21 over_age over_age2
pex ex4_5_mva_quad
reg internal age over21
pex ex4_5_internal_lin
reg internal age age2 over21 over_age over_age2
pex ex4_5_internal_quad

* Table 4.1  Sharp RD estimates of MLDA effects on mortality
gen ext_oth = external - homicide - suicide - mva
foreach x in all mva suicide homicide ext_oth internal alcohol {
    reg `x' age over21, robust
    pex ex4_1_`x'_1
    reg `x' age age2 over21 over_age over_age2, robust
    pex ex4_1_`x'_2
    reg `x' age over21 if agecell >= 20 & agecell <= 22, robust
    pex ex4_1_`x'_3
    reg `x' age age2 over21 over_age over_age2 if agecell >= 20 & agecell <= 22, robust
    pex ex4_1_`x'_4
}

parity_close
