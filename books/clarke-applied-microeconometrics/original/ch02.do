* ---- Equivalence between regression and comparison of means
clear all
set more off
use "data/Bari_et_al_2024.dta", clear

reg biz_ta A if wave==1, robust
scalar coef_treatment = _b[A]

* ---- Equivalence between regression and comparison of means
// Calculate mean for the treatment group
summarize biz_ta if A==1 & wave==1
scalar mean_treatment = r(mean)

// Calculate mean for the control group
summarize biz_ta if A==0 & wave==1
scalar mean_control = r(mean)

// Calculate and display the difference in means
scalar diff_means = mean_treatment - mean_control
display "Coefficient for treatment in regression: " coef_treatment
display "Difference in means (Treatment - Control): " diff_means

// Display the comparison
di "The coefficient from the regression should be equal to the difference in means to demonstrate equivalence."

* ---- Heterogeneity by a baseline covariate \(X\)
//Generate baseline value
gen temp = mpall if wave==0
bys id: egen manage = mean(temp)

//Standardise so mean-zero
sum manage
replace manage = manage-r(mean)

//Interact variable with treatment
gen Amanage = A*manage

* ---- Heterogeneity by a baseline covariate \(X\)
reg biz_ta A Amanage manage if wave==1, robust

* ---- Heterogeneity by a baseline covariate \(X\)
predict yhat if e(sample)==1, xb
twoway line yhat manage if A==1, lcolor(red) lwidth(thick) ///
    || line yhat manage if A==0, lcolor(blue) lwidth(thick) lpattern(dash) ///
     legend(order(1 "Treated" 2 "Untreated") pos(6) rows(1))

* ---- An Exact p-value
clear
input Y W
34 1
27 1
29 1
14 0
18 0
24 0
end

* ---- An Exact p-value
sum Y if W == 1
local mean_Y1 = r(mean)
sum Y if W == 0
local mean_Y0 = r(mean)

// Treatment effect
local tau_hat = `mean_Y1' - `mean_Y0'
dis "Treatment effect is:" `tau_hat'

* ---- An Exact p-value
frame create permutations
cwf permutations
set obs 20
gen permutation = _n
gen effect      = .
cwf default

* ---- An Exact p-value
gen Wperm = .
local t1 = 1
local t2 = 2
local t3 = 3

local j=1
while `t1'<=4 {
    while `t2'<=5 {
        while `t3'<= 6 {
            dis "Treated units are `t1', `t2', `t3'"
            qui replace Wperm = 0
            qui replace Wperm = 1 in `t1'
            qui replace Wperm = 1 in `t2'
            qui replace Wperm = 1 in `t3'
            qui reg Y Wperm
            // Store permuted effect in permutation frame
            qui frame permutations: replace effect = _b[Wperm] in `j'

            // Increase to next permutation
            local ++j
            // Increase so unit 3 goes up by one unit
            local ++t3
        }
        // We have now reached unit 6 for the third treated unit, so increase second treated unit and start again
        local ++t2
        local t3=`t2'+1
    }
    // We have now reached unit 5 for 2nd unit and 6 for the third treated unit
    // so increase first treated unit and start again    
    local ++t1
    local t2=`t1'+1
    local t3=`t2'+1
}

* ---- An Exact p-value
// Change to permutations frame
cwf permutations
list

// Calculate a one sided p-value
count if effect >= effect[1]
local p1side = `r(N)' / 20

// Calculate a two sided p-value
count if abs(effect) >= effect[1]
local p2side = `r(N)' / 20


display "One sided p-value: " `p1side'
display "Two sided p-value: " `p2side'

histogram effect, bins(10) xline(11.333, lcolor(red) lwidth(thick))

* ---- A Real Example
import delimited "data/Banerjee_et_al_2021.csv", clear
regress asset_ind_tot_el1 treatment, robust
local assetEffect = _b[treatment]

* ---- A Real Example
regress ind_fin_el1 treatment, robust
local finEffect = _b[treatment]

* ---- A Real Example
tab treatment
set seed 121316
gen epsilon = rnormal()
sort epsilon

generate Wperm = 1 in 1/525
replace  Wperm = 0 in 526/991

regress asset_ind_tot_el1 Wperm, robust
drop Wperm epsilon

* ---- A Real Example
local Npermut = 10000
local pval = 0
forvalues i=1/`Npermut' {
    qui {
        gen epsilon = rnormal()
        sort epsilon
        generate Wperm = 1 in 1/525
        replace  Wperm = 0 in 526/991
        regress asset_ind_tot_el1 Wperm
    }
    // Increase pval by 1 if permuted effect is larger than true effect
    if abs(_b[Wperm])>abs(`assetEffect') local ++pval
    drop epsilon Wperm
}
dis `pval'
dis `pval'/`Npermut'

* ---- A Real Example
program randomisation_inference
    args varname
    qui: reg `varname' treatment
    local obs_effect = _b[treatment]

    // Set number of permutations
    local Npermut = 10000
    local pval = 0

    forvalues i = 1/`Npermut' {
        // Generate a permuted treatment variable
        qui {
            gen epsilon = rnormal()
            sort epsilon
            generate Wperm = 1 in 1/525
            replace  Wperm = 0 in 526/991
            regress `varname' Wperm
        }
        // Increase pval by 1 if permuted effect is larger than true effect
        if abs(_b[Wperm])>abs(`obs_effect') local ++pval
        drop epsilon Wperm
    }

    // Calculate p-value
    local p_value = `pval' / `Npermut'
    display "The observed effect of " "`varname'" " is " `obs_effect' " and its p-value is " `p_value'
end

* ---- A Real Example
randomisation_inference ind_fin_el1
randomisation_inference asset_ind_tot_el1

* ---- Code Call-out 2.3: Bootstrap
use "data/Chong_et_al_2016.dta", clear
list student_id hhid treat in 1/5

keep if wii_total != . & treat != .
reg wii_total treat

* ---- Code Call-out 2.3: Bootstrap
reg wii_total treat, robust

* ---- Code Call-out 2.3: Bootstrap
preserve
set seed 121316
bsample
list student_id hhid treat in 1/5

* ---- Code Call-out 2.3: Bootstrap
reg wii_total treat
restore

* ---- Code Call-out 2.3: Bootstrap
matrix taus = J(1000, 1, .)
forvalues i = 1/1000 {
  quietly{
    preserve
    bsample
    reg wii_total treat
    matrix define taus[`i',1] = _b[treat]
    restore
  }
}

* ---- Code Call-out 2.3: Bootstrap
clear 
svmat taus, names("taus")

* ---- Code Call-out 2.3: Bootstrap
_pctile taus1, percentiles(2.5 97.5)
local p25 = r(r1)
local p975 = r(r2)
kdensity taus1, scheme(plottig) title("{&tau} Empirical Distribution") xtitle("{&tau}") xlabel(, format(%3.2f)) xline(`p25' `p975', lcolor(red) lpattern(dash)) xline(57.46253, lcolor(gs8) lpattern(solid) lwidth(vthick))

* ---- Code Call-out 2.3: Bootstrap
qui sum taus1
di as text "The variance estimate is: " as result round(r(Var), 0.0001) ///
as text " as such, the standard error estimates is: " as result round(r(sd), 0.0001)
_pctile taus1, percentiles(2.5 97.5)
di as text "The empirical 95% confidence interval is: [" ///
as result round(r(r1), 0.0001) as text "," ///
as result round(r(r2), 0.0001) as text "]."
