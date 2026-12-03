* Heiss and Brunner, Using Python for Introductory Econometrics, Chapter 3 --
* Stata reference run (ch03.do).
clear all
do hp_setup.do
parity_open ch03

use "$hd/gpa1.dta", clear
regress colGPA hsGPA ACT
pex ex3_1
pex sec3_1_ols_matrices
psc sec3_1_ser e(rmse)
local ser = e(rmse)
local n = e(N)
estat vif
regress hsGPA ACT
local vif = 1/(1-e(r2))
quietly summarize hsGPA
pnum sec3_3_mlr_se VIF_hsGPA `vif' SE_hsGPA 1/sqrt(`n')*`ser'/(r(sd)*sqrt((`n'-1)/`n'))*sqrt(`vif')
regress colGPA ACT hsGPA
pex sec3_2_full
local b1 = _b[ACT]
local b2 = _b[hsGPA]
regress hsGPA ACT
pex sec3_2_delta
psc sec3_2_b1_tilde `b1'+`b2'*_b[ACT]
regress colGPA ACT
pex sec3_2_omitted

use "$hd/wage1.dta", clear
generate double ln_wage = log(wage)
regress ln_wage educ exper tenure
pex ex3_2
estat vif
forvalues i = 1/3 {
    local v`r(name_`i')' = r(vif_`i')
}
pnum sec3_4_mlr_vif educ `veduc' exper `vexper' tenure `vtenure'
regress ln_wage educ
pex ex3_6

use "$hd/401k.dta", clear
regress prate mrate age
pex ex3_3

use "$hd/crime1.dta", clear
regress narr86 pcnv ptime86 qemp86
pex ex3_5a
regress narr86 pcnv avgsen ptime86 qemp86
pex ex3_5b

parity_close
