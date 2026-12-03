* ---- Code Call-out 5.1: Treatment Assignment with Imperfect Compliance
import delimited "data/Finkelstein_et_al_2012.csv", clear
rename (er_any_12m ohp_all_ever_survey treatment) (Y D Z)
drop if Y == "NA"
destring Y, replace

* ---- Code Call-out 5.1: Treatment Assignment with Imperfect Compliance
reg Y Z ddd* [pw = weight_12m], vce(cluster household_id)

* ---- Manually Estimating 2SLS: Right Estimates, Wrong Standard Errors
reg D Z ddd* [pw = weight_12m], vce(cluster household_id)

* ---- Manually Estimating 2SLS: Right Estimates, Wrong Standard Errors
predict D_hat, xb
reg Y D_hat ddd* [pw = weight_12m], vce(cluster household_id)

* ---- Manually Estimating 2SLS: Right Estimates, Wrong Standard Errors
ivregress 2sls Y ddd* (D = Z) [pw = weight_12m], vce(cluster household_id)

* ---- 2SLS as the Reduced Form Divided by the First Stage: Indirect Least Squares
* Estimate ITT and retrieve coefficient
qui reg Y Z ddd* [pw = weight_12m], vce(cluster household_id)
scalar itt = _b[Z]

* Estimate first stage and retrieve coefficient
reg D Z ddd* [pw = weight_12m], vce(cluster household_id)
scalar fs = _b[Z]

* Compute Indirect least squares
di "The Indirect Least Squares estimate is " itt / fs

* ---- 2SLS, IV and the Wald Estimator: Equivalent in Setting with a Binary IV and no Covariates
//Estimate 2SLS
ivregress 2sls Y (D=Z)
dis "The 2sls estimate is:" _b[D]

* ---- 2SLS, IV and the Wald Estimator: Equivalent in Setting with a Binary IV and no Covariates
//Estimate Wald
sum Y if Z==1
local YZ1 = r(mean)
sum Y if Z==0
local YZ0 = r(mean)

sum D if Z==1
local DZ1 = r(mean)
sum D if Z==0
local DZ0 = r(mean)

dis "The Wald estimate is:" (`YZ1'-`YZ0')/(`DZ1'-`DZ0')

* ---- 2SLS, IV and the Wald Estimator: Equivalent in Setting with a Binary IV and no Covariates
//Estimate IV
corr Y Z, cov
local CovYZ = r(cov_12)

corr D Z, cov
local CovDZ = r(cov_12)

dis "The IV estimate is:" (`CovYZ')/(`CovDZ')

* ---- Code Call-out 5.2: Characterising Compliers
import delimited "data/Clingingsmith_et_al_2009.csv", clear

* ---- Code Call-out 5.2: Characterising Compliers
keep success hajj2006 female age urban literate

* ---- Code Call-out 5.2: Characterising Compliers
rename (hajj2006 success) (D Z)

* ---- Code Call-out 5.2: Characterising Compliers
reg D Z

dis "Rate of Hajj among individuals who are successful in the visa:"
dis _b[Z]+_b[_cons]

* ---- Covariate Means
gen illiterate = 1 - literate
gen rural = 1 - urban

* ---- Covariate Means
* Matrix to store means
matrix stat_df = J(5,2,.)
matrix colnames stat_df = "Full Sample" "Compliers"
matrix rownames stat_df = "Age" "Female" "Illiterate" "Urban" "Rural"

* Counter to iterate through matrix rows
local rowcounter = 0

* For each covariate
foreach vari of varlist age female illiterate urban rural{
    * Add one to row counter
        local rowcounter = `rowcounter' + 1

    * Summarize variable
    qui sum `vari'

    * Assign the mean
    matrix define stat_df[`rowcounter', 1] = r(mean)
}

* Show matrix
matrix list stat_df

* ---- Computing Abadie’s Kappa
* Estimate instrument propensity score using probit
qui probit Z female age urban literate

* Predict probabilities
predict PrZ1, pr
gen PrZ0 = 1 - PrZ1

* ---- Computing Abadie’s Kappa
* Compute Abadie's kappa
gen Kappa = 1 - ( ( D * ( 1 - Z ) ) / PrZ0 ) - ( ( ( 1 - D ) * Z ) / PrZ1 )

* ---- Computing Abadie’s Kappa
histogram Kappa, scheme(plottig) title("Abadie's Kappa Distribution") ///
 xtitle("Abadie's Kappa") ytitle("") fraction ylabel(, format(%3.2f))

* ---- Computing Abadie’s Kappa
sum PrZ0 PrZ1

* ---- Covariate Means among compliers
*Complier's mean denominator
sum Kappa
scalar PrD1 = r(mean)

* Complier's mean estimate
local rowcounter = 0
foreach vari of varlist age female illiterate urban rural{
    local rowcounter = `rowcounter' + 1
    qui replace `vari' = `vari' * Kappa
    qui sum `vari'
    matrix define stat_df[`rowcounter', 2] = r(mean) / PrD1
}

* Show results
matrix list stat_df

* ---- Code Call-out 5.3: Average Causal Response Functions
import delimited "data/Bhalotra_Clarke_2020.csv", clear

* ---- Code Call-out 5.3: Average Causal Response Functions
forvalues j = 4/11{
  gen fert`j' = (fert >= `j') & (fert != .) 
}

* ---- Code Call-out 5.3: Average Causal Response Functions
keep if datasource == "DHS"

* ---- Code Call-out 5.3: Average Causal Response Functions
* Country code
encode _cou, generate(num_cou)

* Contraceptive intent code
encode contracep_intent, generate(num_contracep_intent)

* Keep families with 3+ childs
keep if three_plus == 1

* ---- Code Call-out 5.3: Average Causal Response Functions
matrix ACR = J(8, 5, .)

* ---- Code Call-out 5.3: Average Causal Response Functions
forvalues j = 4/11 {
    reghdfe fert`j' twin_three_fam malec agefirstbirth [pw=sweight], absorb(motherage num_cou year_birth num_contracep_intent age bord) vce(cluster id)  nofootnote noheader
    matrix define ACR[`j' - 3, 1] = `j'
    matrix define ACR[`j' - 3, 2] = _b[twin_three_fam]
    matrix define ACR[`j' - 3, 3] = _se[twin_three_fam]
    matrix define ACR[`j' - 3, 4] = _b[twin_three_fam] + invnormal(0.025) * _se[twin_three_fam]
    matrix define ACR[`j' - 3, 5] = _b[twin_three_fam] + invnormal(0.975) * _se[twin_three_fam]
}

* ---- Code Call-out 5.3: Average Causal Response Functions
// Assign to data
svmat ACR

// Rename variables
rename (ACR1 ACR2 ACR3 ACR4 ACR5) (Childs_plus Point SE LB UB)

// Generate Plot
twoway scatter Point Childs_plus, mcolor(black) ///
    || line Point  Childs_plus, lcolor(blue) ///
    || rcap UB LB Childs_plus, lcolor(black) ///
    scheme(plottig) yline(0, lcolor(red) lpattern(dash)) ytitle("Estimate") ///
    xtitle("Number of Children") ylabel(, angle(0)) ///
    xlabel(4 "4+" 5 "5+" 6 "6+" 7 "7+" 8 "8+" 9 "9+" 10 "10+" 11 "11+") ///
    legend(off)

* ---- Code Call-out 5.3: Average Causal Response Functions
// Import dataset
import delimited "data/Bhalotra_Clarke_2020.csv", clear

// Gen dummies for at least j children
forvalues j = 4/11 {
  gen fert`j' = (fert >= `j') & (fert != .) 
}

// Keep USA data
keep if datasource == "NHIS"

// Keep if has at least three childs
keep if three_plus == 1

// Matrix to store results
matrix ACR = J(8, 5, .)

local FEs motherage surveyyear ageinterview region motherrace childsex
// Estimates
forvalues j = 4/11 {
    qui reghdfe fert`j' twin_three_fam agefirstbirth  [pw = sweight], absorb(`FEs') vce(cluster mid)
    matrix define ACR[`j'-3, 1] = `j'
    matrix define ACR[`j'-3, 2] = _b[twin_three_fam]
    matrix define ACR[`j'-3, 3] = _se[twin_three_fam]
    matrix define ACR[`j'-3, 4] = _b[twin_three_fam] + invnormal(0.025) * _se[twin_three_fam]
    matrix define ACR[`j'-3, 5] = _b[twin_three_fam] + invnormal(0.975) * _se[twin_three_fam]
}

// Assign to data
svmat ACR   

// Rename variables
rename (ACR1 ACR2 ACR3 ACR4 ACR5) (Childs_plus Point SE LB UB)

// Plot results
twoway scatter Point Childs_plus, mcolor(black) ///
    || line Point  Childs_plus, lcolor(blue) ///
    || rcap UB LB Childs_plus, lcolor(black) ///
    scheme(plottig) yline(0, lcolor(red) lpattern(dash)) ytitle("Estimate") ///
    xtitle("Number of Children") ylabel(, angle(0)) ///
    xlabel(4 "4+" 5 "5+" 6 "6+" 7 "7+" 8 "8+" 9 "9+" 10 "10+" 11 "11+") ///
    legend(off)

* ---- Code Call-out 5.4: Fully Saturating a Model with Controls
use "data/Duflo_et_al_2024", clear
keep if e2_testtaker==1

* ---- Code Call-out 5.4: Fully Saturating a Model with Controls
ivregress 2sls e2_engmath_ASER_theta female i.strata (tarl=anytreat), cluster(schcode)

* ---- Code Call-out 5.4: Fully Saturating a Model with Controls
gen Z1 = anytreat*female
gen Z2 = anytreat*(1-female)

* ---- Code Call-out 5.4: Fully Saturating a Model with Controls
ivregress 2sls e2_engmath_ASER_theta female (tarl=Z1 Z2), cluster(schcode)
local IV2SLS = _b[tarl]

* ---- Code Call-out 5.4: Fully Saturating a Model with Controls
ivregress 2sls e2_engmath_ASER_theta (tarl=anytreat) if female==1, cluster(schcode)
local IV1 = _b[tarl]

ivregress 2sls e2_engmath_ASER_theta (tarl=anytreat) if female==0, cluster(schcode)
local IV2 = _b[tarl]

* ---- Code Call-out 5.4: Fully Saturating a Model with Controls
reg tarl Z1 Z2 female
predict Dhat

sum Dhat if female==1
local V1 = r(Var)

sum Dhat if female==0
local V2 = r(Var)

* ---- Code Call-out 5.4: Fully Saturating a Model with Controls
sum female
local P1 = r(mean)
local P2 = 1-r(mean)

local Vtot   = `P1'*`V1'+`P2'*`V2' 
local omega1 = `P1'*`V1'/`Vtot'
local omega2 = `P2'*`V2'/`Vtot'

* ---- Code Call-out 5.4: Fully Saturating a Model with Controls
local IVweighted = `IV1'*`omega1' + `IV2'*`omega2'
dis "Original 2SLS is " string(`IV2SLS', "%9.5f")
dis "Weighted IV is " string(`IVweighted', "%9.5f")

* ---- Code Call-out 5.4: Fully Saturating a Model with Controls
drop Z1 Z2 Dhat
levelsof strata, local(stratvals)
local i = 1
foreach s of local stratvals {
    foreach w of numlist 0 1 {
        gen X`i' = strata==`s'&female==`w'
        gen Z`i' = X`i'*anytreat

        // Confirm variation of Z within this covariate level
        qui sum anytreat if X`i'==1
        if r(sd)==0 drop X`i' Z`i'

        local ++i
    }
}
// Drop a number of variables where there is no variation in endogenous variable by IV
drop X33 Z33 X34 Z34

* ---- Code Call-out 5.4: Fully Saturating a Model with Controls
ivregress 2sls e2_engmath_ASER_theta X* (tarl=Z*), cluster(schcode)
local IV2SLS = _b[tarl]

* ---- Code Call-out 5.4: Fully Saturating a Model with Controls
foreach var of varlist X* {
    qui ivregress 2sls e2_engmath_ASER_theta (tarl=anytreat) if `var'==1, cluster(schcode)
    local IV`var' = _b[tarl]
}

* ---- Code Call-out 5.4: Fully Saturating a Model with Controls
// Calculate predicted value of first stage 
reg tarl Z* X* 
predict Dhat

// Calculate elements for weight of each group, as well as the sum of all weights
local Vtot = 0
foreach var of varlist X* {
    qui sum Dhat if `var'==1
    local V`var' = r(Var)
    qui sum `var'
    local P`var' = r(mean)
    local Vtot = `Vtot' + `P`var''*`V`var''
}

* ---- Code Call-out 5.4: Fully Saturating a Model with Controls
local IVweight = 0
local omega    = 0
foreach var of varlist X* {
    local omega`var' = `P`var''*`V`var''/`Vtot'
    local omega = `omega'+`omega`var''

    local IVweight = `IVweight' + `IV`var''*`omega`var''
}
dis "Confirming weights: " string(`omega', "%9.5f")

dis "Original 2SLS is " string(`IV2SLS', "%9.5f")
dis "Weighted IV is " string(`IVweight', "%9.5f")
