* Clarke, Applied Microeconometrics, Chapter 5 -- instrumental variables (ch05.do)
* The author's Stata code on the .dta files (the book imports the .csv
* versions), with the twins example on the 10% sample of Bhalotra and
* Clarke's data; graphs left out; results exported for tools/compare.py.
clear all
do cl_setup.do
parity_open ch05

* -- Oregon health insurance experiment
use "$cl/Finkelstein_et_al_2012.dta", clear
rename (er_any_12m ohp_all_ever_survey treatment) (Y D Z)
drop if Y == "NA"
destring Y, replace
reg Y Z ddd* [pw = weight_12m], vce(cluster household_id)
pex ex5_1_itt
scalar itt = _b[Z]
reg D Z ddd* [pw = weight_12m], vce(cluster household_id)
pex ex5_1_fs
scalar fs = _b[Z]
predict D_hat, xb
reg Y D_hat ddd* [pw = weight_12m], vce(cluster household_id)
pex ex5_1_manual
ivregress 2sls Y ddd* (D = Z) [pw = weight_12m], vce(cluster household_id)
pcoef ex5_1_2sls D
pnum ex5_1_ils itt itt fs fs ils itt/fs

ivregress 2sls Y (D=Z)
pex ex5_2_iv
sum Y if Z==1
local YZ1 = r(mean)
sum Y if Z==0
local YZ0 = r(mean)
sum D if Z==1
local DZ1 = r(mean)
sum D if Z==0
local DZ0 = r(mean)
corr Y Z, cov
local CovYZ = r(cov_12)
corr D Z, cov
local CovDZ = r(cov_12)
pnum ex5_2_wald wald (`YZ1'-`YZ0')/(`DZ1'-`DZ0') cov_ratio `CovYZ'/`CovDZ'

* -- Hajj lottery and Abadie's kappa
use "$cl/Clingingsmith_et_al_2009.dta", clear
keep success hajj2006 female age urban literate
rename (hajj2006 success) (D Z)
reg D Z
pex ex5_3_fs
psc ex5_3_compliance _b[Z]+_b[_cons]
gen illiterate = 1 - literate
gen rural = 1 - urban
matrix stat_df = J(5,2,.)
local rowcounter = 0
foreach vari of varlist age female illiterate urban rural {
    local rowcounter = `rowcounter' + 1
    qui sum `vari'
    matrix define stat_df[`rowcounter', 1] = r(mean)
}
probit Z female age urban literate
pex ex5_3_probit
predict PrZ1, pr
gen PrZ0 = 1 - PrZ1
gen Kappa = 1 - ( ( D * ( 1 - Z ) ) / PrZ0 ) - ( ( ( 1 - D ) * Z ) / PrZ1 )
sum Kappa
scalar PrD1 = r(mean)
local rowcounter = 0
foreach vari of varlist age female illiterate urban rural {
    local rowcounter = `rowcounter' + 1
    qui replace `vari' = `vari' * Kappa
    qui sum `vari'
    matrix define stat_df[`rowcounter', 2] = r(mean) / PrD1
}
matrix list stat_df
pvec ex5_3_means m stat_df

* -- twins and fertility (10% sample)
use "$cl/Bhalotra_Clarke_10percent_2020.dta", clear
forvalues j = 4/11 {
  gen fert`j' = (fert >= `j') & (fert != .)
}
preserve
keep if datasource == "DHS"
encode _cou, generate(num_cou)
encode contracep_intent, generate(num_contracep_intent)
keep if three_plus == 1
forvalues j = 4/11 {
    reghdfe fert`j' twin_three_fam malec agefirstbirth [pw=sweight], absorb(motherage num_cou year_birth num_contracep_intent age bord) vce(cluster id) nofootnote noheader
    pcoef ex5_4_dhs_`j' twin_three_fam
}
restore
keep if datasource == "NHIS"
keep if three_plus == 1
local FEs motherage surveyyear ageinterview region motherrace childsex
forvalues j = 4/11 {
    qui reghdfe fert`j' twin_three_fam agefirstbirth [pw = sweight], absorb(`FEs') vce(cluster mid)
    pcoef ex5_4_nhis_`j' twin_three_fam
}

* -- Teaching at the Right Level
use "$cl/Duflo_et_al_2024", clear
keep if e2_testtaker==1
ivregress 2sls e2_engmath_ASER_theta female i.strata (tarl=anytreat), cluster(schcode)
pcoef ex5_5_iv tarl female
gen Z1 = anytreat*female
gen Z2 = anytreat*(1-female)
ivregress 2sls e2_engmath_ASER_theta female (tarl=Z1 Z2), cluster(schcode)
pcoef ex5_5_iv_sex tarl female
local IV2SLS = _b[tarl]
ivregress 2sls e2_engmath_ASER_theta (tarl=anytreat) if female==1, cluster(schcode)
local IV1 = _b[tarl]
ivregress 2sls e2_engmath_ASER_theta (tarl=anytreat) if female==0, cluster(schcode)
local IV2 = _b[tarl]
reg tarl Z1 Z2 female
predict Dhat
sum Dhat if female==1
local V1 = r(Var)
sum Dhat if female==0
local V2 = r(Var)
sum female
local P1 = r(mean)
local P2 = 1-r(mean)
local Vtot   = `P1'*`V1'+`P2'*`V2'
local omega1 = `P1'*`V1'/`Vtot'
local omega2 = `P2'*`V2'/`Vtot'
local IVweighted = `IV1'*`omega1' + `IV2'*`omega2'
pnum ex5_5_weighted iv_2sls `IV2SLS' iv1 `IV1' iv2 `IV2' omega1 `omega1' omega2 `omega2' iv_weighted `IVweighted'
drop Z1 Z2 Dhat
levelsof strata, local(stratvals)
local i = 1
foreach s of local stratvals {
    foreach w of numlist 0 1 {
        gen X`i' = strata==`s'&female==`w'
        gen Z`i' = X`i'*anytreat
        qui sum anytreat if X`i'==1
        if r(sd)==0 drop X`i' Z`i'
        local ++i
    }
}
drop X33 Z33 X34 Z34
ivregress 2sls e2_engmath_ASER_theta X* (tarl=Z*), cluster(schcode)
pcoef ex5_5_iv_cells tarl
local IV2SLS = _b[tarl]
foreach var of varlist X* {
    qui ivregress 2sls e2_engmath_ASER_theta (tarl=anytreat) if `var'==1, cluster(schcode)
    local IV`var' = _b[tarl]
}
reg tarl Z* X*
predict Dhat
local Vtot = 0
foreach var of varlist X* {
    qui sum Dhat if `var'==1
    local V`var' = r(Var)
    qui sum `var'
    local P`var' = r(mean)
    local Vtot = `Vtot' + `P`var''*`V`var''
}
local IVweight = 0
local omega    = 0
foreach var of varlist X* {
    local omega`var' = `P`var''*`V`var''/`Vtot'
    local omega = `omega'+`omega`var''
    local IVweight = `IVweight' + `IV`var''*`omega`var''
}
pnum ex5_5_cells iv_2sls `IV2SLS' omega_sum `omega' iv_weighted `IVweight'

parity_close
