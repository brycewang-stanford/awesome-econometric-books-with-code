* ---- Code Call-out 3.1 - Propensity Score Matching and Job Training Programs
clear all
set more off

// Load the data
use "data/Dehejia_Wahba_2002.dta", clear

// Generate a number of additional variables
gen age2    = age*age
gen age3    = age*age*age
gen educ2   = education*education
gen u74     = (re74!=0)
gen u75     = (re75!=0)
gen edure74 = education*re74

// Mark observational and experimental data sets
gen observational = data_id=="CPS1"|treat==1
gen experimental  = data_id=="Dehejia-Wahba Sample"

* ---- Code Call-out 3.1 - Propensity Score Matching and Job Training Programs
// Estimate logit model and Pr(X)
logit treat age age2 age3 education educ2 ///
      married nodegree black hispanic re74 ///
      re75 u74 u75 edure74 if observational==1, noconstant
predict pscore if observational==1
sum pscore, d

// Graph propensity score
twoway kdensity pscore if treat==1, bw(0.01) ///
 ||    kdensity pscore if treat==0, bw(0.01) ///
scheme(plottig) legend(order(1 "Treated" 2 "Control") ///
pos(1) ring(0))

* ---- Code Call-out 3.1 - Propensity Score Matching and Job Training Programs
// Graph propensity score
twoway kdensity pscore if treat==1&pscore>0.1, bw(0.02) ///
 ||    kdensity pscore if treat==0&pscore>0.1, bw(0.02) ///
scheme(plottig) legend(order(1 "Treated" 2 "Control") ///
pos(1) ring(0)) xlabel(0.1(0.2)0.9, format(%03.1f))

* ---- Nearest Neighbour Matching without Replacement
// Set local for all predictor variables
local xvars age age2 age3 education educ2 ///
     married nodegree black hispanic re74 ///
     re75 u74 u75 edure74

// Generate frame for our matched data
frame create NN
frame NN {
    foreach var in re78 pscore treat `xvars' {
        gen `var' = .
    }
}

// Determine observations for NN matched frame
count if treat==1
local N_tc = r(N)*2
frame NN: set obs `N_tc'

* ---- Nearest Neighbour Matching without Replacement
// Preserve data to begin matching (sort by match order)
preserve
gen treatAlt = treat==0
sort treatAlt pscore, stable
gen unit_sorted = _n

// We will use j to store units in the NN frame
local j = 1
// Iterate over treated units, searching for min distance 
forvalues i = 1/185 {
    // Store information for treated unit
    foreach var of varlist pscore re78 treat `xvars' {
        local `var'_t = `var'[`i']
    } 

    // Store information for closest control
    qui gen double pscore_diff = abs(pscore-`pscore_t') if treat==0
    sort pscore_diff, stable
    foreach var of varlist pscore re78 treat `xvars' {
        local `var'_c = `var'[1]
    } 

    // Store information in frame
    frame NN {
        // Store treated information
        foreach var of varlist pscore re78 treat `xvars' {
            qui replace `var' = ``var'_t' in `j'
        } 
        local ++j

        // Store control information
        foreach var of varlist pscore re78 treat `xvars' {
            qui replace `var' = ``var'_c' in `j'
        } 
        local ++j
    }

    // Remove matched control, and re-sort
    qui drop in 1
    drop pscore_diff
    sort unit_sorted
}

restore

* ---- Nearest Neighbour Matching without Replacement
cwf NN
sum re78 if treat==1
local ytreat = r(mean)
sum re78 if treat==0
local ycontr = r(mean)

dis "Difference in means is: " `ytreat'-`ycontr'

cwf default

* ---- Nearest Neighbour Matching without Replacement
local xvars age age2 age3 education educ2 ///
     married nodegree black hispanic re74 ///
     re75 u74 u75 edure74

// Generate frame for our matched data
frame create NN_a
frame NN_a {
    foreach var in re78 pscore treat `xvars' {
        gen `var' = .
    }
}

// Determine observations for NN matched frame
qui count if treat==1
local N_tc = r(N)*2
frame NN_a: qui set obs `N_tc'

// Preserve data to begin matching (sort by match order)
preserve
gen treatAlt = treat==0
gen pscoreAlt = pscore*-1
sort treatAlt pscoreAlt, stable
gen unit_sorted = _n

// Search for min distance to each unit
local j = 1
forvalues i = 1/185 {
    // Store information for treated unit
    foreach var of varlist pscore re78 treat `xvars' {
        local `var'_t = `var'[`i']
    } 

    // Store information for closest control
    qui gen double pscore_diff = abs(pscore-`pscore_t') if treat==0
    sort pscore_diff, stable
    foreach var of varlist pscore re78 treat `xvars' {
        local `var'_c = `var'[1]
    } 

    // Store information in frame
    frame NN_a {
        // Store treated information
        foreach var of varlist pscore re78 treat `xvars' {
            qui replace `var' = ``var'_t' in `j'
        } 
        local ++j

        // Store control information
        foreach var of varlist pscore re78 treat `xvars' {
            qui replace `var' = ``var'_c' in `j'
        } 
        local ++j
    }

    // Remove matched control, and re-sort
    qui drop in 1
    drop pscore_diff
    sort unit_sorted
}
restore

* ---- Nearest Neighbour Matching without Replacement
cwf NN_a
sum re78 if treat==1
local ytreat = r(mean)
sum re78 if treat==0
local ycontr = r(mean)

dis "Difference in means is: " `ytreat'-`ycontr'

cwf default

* ---- Nearest Neighbour Matching without Replacement
// Set local for all predictor variables
local xvars age age2 age3 education educ2 ///
     married nodegree black hispanic re74 ///
     re75 u74 u75 edure74

// Generate frame for our matched data
frame create NN_r
frame NN_r {
    foreach var in re78 pscore treat `xvars' {
        gen `var' = .
    }
}

// Determine observations for NN matched frame
qui count if treat==1
local N_tc = r(N)*2
frame NN_r: qui set obs `N_tc'

// Preserve data to begin matching (sort by match order)
preserve
set seed 1213
gen random = rnormal()
gsort -treat random
gen unit_sorted = _n

// Search for min distance to each unit
local j = 1
forvalues i = 1/185 {
    // Store information for treated unit
    foreach var of varlist pscore re78 treat `xvars' {
        local `var'_t = `var'[`i']
    } 

    // Store information for closest control
    qui gen double pscore_diff = abs(pscore-`pscore_t') if treat==0
    sort pscore_diff, stable
    foreach var of varlist pscore re78 treat `xvars' {
        local `var'_c = `var'[1]
    } 

    // Store information in frame
    frame NN_r {
        // Store treated information
        foreach var of varlist pscore re78 treat `xvars' {
            qui replace `var' = ``var'_t' in `j'
        } 
        local ++j

        // Store control information
        foreach var of varlist pscore re78 treat `xvars' {
            qui replace `var' = ``var'_c' in `j'
        } 
        local ++j
    }

    // Remove matched control, and re-sort
    qui drop in 1
    drop pscore_diff
    sort unit_sorted
}
restore

* ---- Nearest Neighbour Matching without Replacement
cwf NN_r
sum re78 if treat==1
local ytreat = r(mean)
sum re78 if treat==0
local ycontr = r(mean)

dis "Difference in means is: " `ytreat'-`ycontr'

cwf default

* ---- Nearest Neighbour Matching with Replacement
// Set local for all predictor variables
local xvars age age2 age3 education educ2 ///
     married nodegree black hispanic re74 ///
     re75 u74 u75 edure74

// Generate frame for our matched data
frame create NN_rep
frame NN_rep {
    foreach var in re78 pscore treat `xvars' {
        gen `var' = .
    }
}

// Determine observations for NN matched frame
qui count if treat==1
local N_tc = r(N)*2
frame NN_rep: qui set obs `N_tc'

// Preserve data to begin matching (sort by match order)
preserve
gen treatAlt = treat==0
sort treatAlt, stable
gen unit_sorted = _n

// Search for min distance to each unit
local j = 1
forvalues i = 1/185 {
    // Store information for treated unit
    foreach var of varlist pscore re78 treat `xvars' {
        local `var'_t = `var'[`i']
    } 

    // Store information for closest control
    qui gen pscore_diff = abs(pscore-`pscore_t') if treat==0
    sort pscore_diff, stable
    list in 1/2
    foreach var of varlist pscore re78 treat `xvars' {
        local `var'_c = `var'[1]
    } 

    // Store information in frame
    frame NN_rep {
        // Store treated information
        foreach var of varlist pscore re78 treat `xvars' {
            qui replace `var' = ``var'_t' in `j'
        } 
        local ++j

        // Store control information
        foreach var of varlist pscore re78 treat `xvars' {
            qui replace `var' = ``var'_c' in `j'
        } 
        local ++j
    }

    // Re-sort (do not drop matched control!)
    drop pscore_diff
    sort unit_sorted
}
restore

* ---- Nearest Neighbour Matching with Replacement
cwf NN_rep
sum re78 if treat==1
local ytreat = r(mean)
sum re78 if treat==0
local ycontr = r(mean)

dis "Difference in means is: " `ytreat'-`ycontr'

cwf default

* ---- Caliper Matching
// Preserve data to begin matching (sort by dataset order)
gen treatAlt = treat==0
sort treatAlt, stable
gen unit_sorted = _n

//Iterate through calipers
foreach cal in 1 5 10 {
    local caliper = `cal'/100000
    dis "Working with caliper `caliper'"

    frame create caliper_`cal'
    frame caliper_`cal' {
        foreach var in re78 pscore treat `xvars' {
            gen `var' = .
        }
    }
    //set 370 observatiosn (185 treated plus 185 controls)
    frame caliper_`cal': qui set obs 370


    // Search for min distance to each unit
    local j = 1
    forvalues i = 1/185 {
        // Store information for treated unit
        foreach var of varlist pscore re78 treat `xvars' {
            local `var'_t = `var'[`i']
        }

        // Store information for closest control(s)
        preserve
        qui gen pscore_diff = abs(pscore-`pscore_t') if treat==0
        sort pscore_diff, stable

        // check if observations within caliper, or else keep nearest
        qui count if pscore_diff<=`caliper'
        if r(N)>0 qui keep if pscore_diff<=`caliper'
        else      qui keep in 1

        collapse pscore re78 `xvars' treat
        foreach var of varlist pscore re78 treat `xvars' {
            local `var'_c = `var'[1]
        }
    
        // Store information in frame
        frame caliper_`cal' {
            // Store treated information
            foreach var of varlist pscore re78 treat `xvars' {
                qui replace `var' = ``var'_t' in `j'
            }
            local ++j

            // Store control information
            foreach var of varlist pscore re78 treat `xvars' {
                qui replace `var' = ``var'_c' in `j'
            }
            local ++j
        }
        restore

        // Remove matched control, and re-sort
        sort unit_sorted, stable
    }
}

* ---- Caliper Matching
foreach cal in 1 5 10 {
    dis "Caliper" `cal'/100000
    cwf caliper_`cal'
    qui sum re78 if treat==1
    local ytreat = r(mean)
    qui sum re78 if treat==0
    local ycontr = r(mean)

    dis "Difference in means is: " `ytreat'-`ycontr'

    cwf default
}

* ---- Bringing things together
//Generate means and effect for experimental sample
frame create NSW
frame NSW: set obs 1
foreach var in re78 pscore `xvars' {
    frame NSW: qui gen `var' = .
    qui sum `var' if treat==1 & experimental==1
    frame NSW: qui replace `var' = r(mean)
}
reg re78 treat if experimental==1
frame NSW: gen effect = _b[treat]


//Generate means and effect for observational sample
frame create CPS
frame CPS: set obs 1
foreach var in re78 pscore `xvars' {
    frame CPS: qui gen `var' = .
    qui sum `var' if observational==1&treat==0
    frame CPS: qui replace `var' = r(mean)
}
reg re78 treat if observational==1
frame CPS: gen effect = _b[treat]

* ---- Bringing things together
local titles NSW CPS Rand LtH HtL NN C1 C5 C10

tokenize `titles'
foreach line in NSW CPS {
    cwf `line'
    foreach var of varlist * {
        format `var' %04.2f
    }
    format re74 %7.0gc
    format re75 %7.0gc
    format effect %6.0gc

    //display row title (no line break)
    dis "`1'" _continue
    //display row contents
    list pscore age education black hispanic nodegree married re74 re75 u74 u75 effect, noheader compress clean noobs table linesize(90)
    macro shift
}

dis "Without replacement"
foreach line in NN NN_a NN_r NN_rep caliper_1 caliper_5 caliper_10 {
    if "`line'"=="NN_r" dis "With replacement"
    cwf `line'
    qui regress re78 treat
    gen effect = _b[treat]
    qui keep if treat==0
    collapse pscore age education black hispanic nodegree married re74 re75 u74 u75 effect

    foreach var of varlist * {
        format `var' %04.2f
    }
    format re74 %6.0gc
    format re75 %6.0gc
    format effect %6.0gc

    //Display row title
    dis "`1'" _continue
    //Display row contents
    list pscore age education black hispanic nodegree married re74 re75 u74 u75 effect, noheader compress clean noobs table linesize(90)
    macro shift
}

* ---- Code Call-out 3.2 - Considering Overlap and Variable Balance
clear all
set more off

// Load the dataset
use "data/Almond_et_al_2005.dta", clear

// generate required strings
gen mmarried_num  = mmarried =="Married"
gen mbsmoke_num   = mbsmoke  =="Smoker"
gen fbaby_num     = fbaby    =="Yes"

// Store covariate names
local covariates mmarried_num mage fage mrace frace medu fbaby_num monthslb ///
                 fhisp foreign order prenatal deadkids lbweight

* ---- Code Call-out 3.2 - Considering Overlap and Variable Balance
logit mbsmoke_num `covariates'
predict pscore, pr

* ---- Code Call-out 3.2 - Considering Overlap and Variable Balance
sort pscore
gen cdf = _n/_N

twoway scatter cdf pscore, ///
    xtitle("Propensity Score") xlabel(, format("%03.1f")) ///
    ytitle("Cumulative density") ylabel(, format("%03.1f"))

* ---- Code Call-out 3.2 - Considering Overlap and Variable Balance
// Generate frame for our matched data
frame create matched_data
frame matched_data {
    foreach var in mbsmoke_num bweight pscore `covariates' {
        gen `var' = .
    }
}

// Determine observations for NN matched frame
count if mbsmoke_num==1
local N_tc = r(N)*2
frame matched_data: set obs `N_tc'

// Preserve data to begin matching (sort by match order)
preserve
gen treatAlt = mbsmoke_num==0
sort treatAlt pscore, stable
gen unit_sorted = _n

// We will use j to store units in the NN frame
local j = 1
// Iterate over treated units, searching for min distance 
forvalues i = 1/864 {
    // Store information for treated unit
    foreach var of varlist pscore bweight mbsmoke_num `covariates' {
        local `var'_t = `var'[`i']
    } 

    // Store information for closest control
    qui gen double pscore_diff = abs(pscore-`pscore_t') if mbsmoke_num==0
    sort pscore_diff, stable
    foreach var of varlist pscore bweight mbsmoke_num `covariates' {
        local `var'_c = `var'[1]
    } 

    // Store information in frame
    frame matched_data {
        // Store treated information
        foreach var of varlist pscore bweight mbsmoke_num `covariates' {
            qui replace `var' = ``var'_t' in `j'
        } 
        local ++j

        // Store control information
        foreach var of varlist pscore bweight mbsmoke_num `covariates' {
            qui replace `var' = ``var'_c' in `j'
        } 
        local ++j
    }

    // Remove matched control, and re-sort
    qui drop in 1
    drop pscore_diff
    sort unit_sorted
}

restore

* ---- Code Call-out 3.2 - Considering Overlap and Variable Balance
// Check sample sizes (should be 864 and 864)
cwf matched_data
count if mbsmoke_num == 1
count if mbsmoke_num == 0
cwf default

* ---- Trimming to Ensure Common Support
// Visualization of Propensity Score overlap
twoway ///
    (histogram pscore if mbsmoke_num == 0, percent color(blue%40) lcolor(black) bin(50)) ///
    (histogram pscore if mbsmoke_num == 1, percent color(red%40)  lcolor(black) bin(50)), ///
    legend(order(1 "Mother did not smoke" 2 "Mother smoked") title("Mother's Smoking")) ///
    xtitle("Propensity score") xlabel(, format("%03.1f")) ///
    ytitle("Frequency")

* ---- Trimming to Ensure Common Support
* Separate treated and control groups based on the defined labels
display "Overlap Check for Propensity Scores:"

quietly summarize pscore if mbsmoke_num == 1
display "Smoking status Yes (Treated): min pscore = " r(min) "   max pscore = " r(max)

quietly summarize pscore if mbsmoke_num == 0
display "Smoking status No (Control): min pscore = " r(min) "   max pscore = " r(max)

* ---- Minima and Maxima Comparison
* Get min and max of the propensity score by group
quietly summarize pscore if mbsmoke_num == 1
local min_treat = r(min)
local max_treat = r(max)

quietly summarize pscore if mbsmoke_num == 0
local min_control = r(min)
local max_control = r(max)

display "Min treated  = `min_treat'"
display "Max treated  = `max_treat'"
display "Min control  = `min_control'"
display "Max control  = `max_control'"

* Define Common Support
local cs_min = max(`min_treat', `min_control')
local cs_max = min(`max_treat', `max_control')

display "Common Support Min = `cs_min'"
display "Common Support Max = `cs_max'"

* Generate an indicator for observations within the common support
gen in_support = pscore>=`cs_min' & pscore<=`cs_max'

display "Total kept (within support):"
count if in_support

display "Treated kept:"
count if mbsmoke_num == 1 & in_support

display "Control kept:"
count if mbsmoke_num == 0 & in_support

* ---- Minima and Maxima Comparison
* Visualization: Histogram of overlap after trimming
twoway ///
    (histogram pscore if mbsmoke_num==0&in_support==1, ///
        percent color(blue%40) lcolor(black) bin(50)) ///
    (histogram pscore if mbsmoke_num==1&in_support==1, ///
        percent color(red%40)  lcolor(black) bin(50)), ///
    legend(order(1 "Mother did not smoke" 2 "Mother smoked") title("Mother's smoking status")) ///
    xtitle("Propensity score") xlabel(, format("%03.1f")) ///
    ytitle("Frequency")

* ---- Trimming based on the support region
* Kernel density plot
twoway ///
    (kdensity pscore if mbsmoke_num==1, kernel(gaussian) lcolor(blue) lwidth(medthick)) ///
    (kdensity pscore if mbsmoke_num==0, kernel(gaussian) lcolor(red)  lwidth(medthick)), ///
    legend(order(1 "X == 1 (treated)" 2 "X == 0 (control)")) ///
    xtitle("Propensity score") xlabel(, format("%03.1f")) ///
    ytitle("Density") ///
    graphregion(color(white))

* ---- Trimming based on the support region
kdensity pscore if mbsmoke_num==0, at(pscore) gen(pscorefit0 density0) kernel(gaussian)
kdensity pscore if mbsmoke_num==1, at(pscore) gen(pscorefit1 density1) kernel(gaussian)

* ---- Trimming based on the support region
local cq = 0.05
count if density1>`cq' & density0>`cq'
local nkeep = r(N)
count
local ntotal = r(N)
local pkeep = (`nkeep'/`ntotal') * 100

display "Setting density at " `cq' " results in " %9.6f `pkeep' "% of data being kept"

* ---- Trimming based on the support region
local cq = 0.25
count if (density1 > `cq' & density0 > `cq')
local nkeep = r(N)
local pkeep = (`nkeep'/`ntotal') * 100

display "Setting density at " `cq' " results in " %9.6f `pkeep' "% of data kept"

* ---- Trimming based on the support region
// Finding optimal density cutoff to keep 98% of data (trim 2%)...

local pkeep = 100
local cq = 0
local delta = 0.0001
local iter = 0

quietly {
    while `pkeep' > 98 {
        local cq = `cq' + `delta'
        count if (density1 > `cq' & density0 > `cq')
        local nkeep = r(N)
        local pkeep = (`nkeep'/`ntotal') * 100
        local iter = `iter' + 1
        
        * Show progress every 500 iterations
        if mod(`iter', 500) == 0 {
            noisily display "Iteration `iter': cq = " %8.6f `cq' ", pkeep = " %6.3f `pkeep' "%"
        }
    }
}


display "The trim value is " %10.8f `cq'
display "Resulting in a final dataset of `nkeep' observations"
display "This represents " %6.3f `pkeep' "% of data"

* ---- Trimming based on the support region
// Filter the dataset with the values that meet the final threshold
gen smith_todd_keep = (density1 > `cq' & density0 > `cq')

// Save dataset trimmed_data 
display "Observations kept by group after Smith-Todd trimming:"
tab mbsmoke_num if smith_todd_keep==1

* ---- Trimming based on the support region
twoway ///
    (histogram pscore if mbsmoke_num==0 & smith_todd_keep==1, ///
        percent color(blue%40) lcolor(black) bin(30)) ///
    (histogram pscore if mbsmoke_num==1 & smith_todd_keep==1, ///
        percent color(red%40) lcolor(black) bin(30)), ///
    legend(order(1 "Mother did not smoke" 2 "Mother smoked")) ///
    xtitle("Propensity score") xlabel(, format("%03.1f")) ///
    ytitle("Density") ///
    graphregion(color(white))

* ---- t-Tests of Balance
* IMPORTANT: Define the list of covariates first
global covariates "mmarried_num mage fage mrace frace medu fbaby_num monthslb fhisp foreign order prenatal deadkids lbweight"

* Create matrix to store results
matrix balance_before = J(14, 3, .)

* Row names
matrix rownames balance_before = ///
    "Married" "Mother_Age" "Father_Age" "Mother_Race" ///
    "Father_Race" "Mother_Edu" "First_Baby" "Months_Last_Birth" ///
    "Father_Hisp" "Mother_Foreign" "Birth_Order" "Prenatal" ///
    "Previous_Death" "Low_Birth_Weight"

* Column names
matrix colnames balance_before = "t_statistic" "p_value" "Reject_Null"

* Loop to fill the matrix
local row = 1
foreach var of global covariates {
    quietly ttest `var', by(mbsmoke_num) unequal
    matrix balance_before[`row', 1] = r(t)
    matrix balance_before[`row', 2] = r(p)
    matrix balance_before[`row', 3] = (r(p) < 0.05)
    local ++row
}

* ---- t-Tests of Balance
display "Balance before matching (t-test)"
matrix list balance_before, format(%9.6f)

* ---- t-Tests of Balance
// Evaluate after matching
cwf matched_data

// Create matrix to store results
matrix balance_after = J(14, 3, .)

matrix rownames balance_after = ///
    "Married" "Mother_Age" "Father_Age" "Mother_Race" ///
    "Father_Race" "Mother_Edu" "First_Baby" "Months_Last_Birth" ///
    "Father_Hisp" "Mother_Foreign" "Birth_Order" "Prenatal" ///
    "Previous_Death" "Low_Birth_Weight"

matrix colnames balance_after = "t_statistic" "p_value" "Reject_Null"

// Loop to fill the matrix
local row = 1
foreach var of global covariates {
    quietly ttest `var', by(mbsmoke_num) unequal
    matrix balance_after[`row', 1] = r(t)
    matrix balance_after[`row', 2] = r(p)
    matrix balance_after[`row', 3] = (r(p) < 0.05)
    local ++row
}

// Show matrix
display "Balance after matching (t-test)"
matrix list balance_after, format(%9.6f)

cwf default

* ---- Standardised mean differences
capture program drop calc_smd
program define calc_smd, rclass
    syntax varname, treat(varname)
    
    quietly summarize `varlist' if `treat' == 1
    local mean1 = r(mean)
    local var1 = r(Var)
    
    quietly summarize `varlist' if `treat' == 0
    local mean0 = r(mean)
    local var0 = r(Var)
    
    local pooled_std = sqrt((`var1' + `var0') / 2)
    local smd = (`mean1' - `mean0') / `pooled_std'
    
    return scalar smd = `smd'
end

* ---- Standardised mean differences
* Calculate standardized mean differences before and after matching
matrix smd_results = J(14, 2, .)
matrix rownames smd_results = "Married" "Mother_Age" "Father_Age" "Mother_Race" ///
    "Father_Race" "Mother_Edu" "First_Baby" "Months_Last_Birth" "Father_Hisp" ///
    "Mother_Foreign" "Birth_Order" "Prenatal" "Previous_Death" "Low_Birth_Weight"
matrix colnames smd_results = "Unadjusted" "Adjusted"

local row = 1
foreach var of global covariates {
    // Unadjusted (full sample)
    quietly calc_smd `var', treat(mbsmoke_num)
    matrix smd_results[`row', 1] = r(smd)
    
    // Adjusted (matched sample only)
    cwf matched_data
    quietly calc_smd `var', treat(mbsmoke_num)
    matrix smd_results[`row', 2] = r(smd)

    cwf default    
    local ++row
}

matrix list smd_results, format(%9.6f)

* ---- Standardised mean differences
// Plot
preserve
clear
svmat smd_results, names(col)
gen covariate = ""
gen id = _n
local row = 1
foreach var of global covariates {
    quietly replace covariate = "`var'" in `row'
    local ++row
}

label define cov_labels ///
    1 "Married" 2 "Mother's Age" 3 "Father's Age" 4 "Mother's Race" ///
    5 "Father's Race" 6 "Mother's Education" 7 "First Baby" ///
    8 "Months Since Last Birth" 9 "Father Hispanic" 10 "Mother Foreign Born" ///
    11 "Birth Order" 12 "Prenatal Care" 13 "Previous Child Death" ///
    14 "Low Birth Weight"
label values id cov_labels

twoway ///
    (scatter id Unadjusted, mcolor(blue) msize(large) msymbol(O)) ///
    (scatter id Adjusted, mcolor(red) msize(large) msymbol(O)), ///
    xline(0, lcolor(gray) lpattern(dash)) ///
    ylabel(1(1)14, valuelabel angle(0) labsize(vsmall)) ///
    ytitle("") xtitle("Standardized Mean Differences") ///
    legend(order(1 "Unadjusted" 2 "Adjusted") cols(1) pos(11) ring(0)) ///
    xlabel(, format("%03.1f")) scheme(white_tableau)
    
restore

* ---- Comparing Covariate Balance Before and After Trimming
// Generate match based on trimmed data
keep if smith_todd_keep==1

display "Performing matching on trimmed data..."
frame create matched_data_trimmed
frame matched_data_trimmed {
    foreach var in mbsmoke_num bweight pscore `covariates' {
        gen `var' = .
    }
}

// Determine observations for NN matched frame
count if mbsmoke_num==1
local N_t  = r(N)
local N_tc = r(N)*2
frame matched_data_trimmed: set obs `N_tc'

// Preserve data to begin matching (sort by match order)
preserve
gen treatAlt = mbsmoke_num==0
sort treatAlt pscore, stable
gen unit_sorted = _n

// We will use j to store units in the NN frame
local j = 1
// Iterate over treated units, searching for min distance 
forvalues i = 1/`N_t' {
    // Store information for treated unit
    foreach var of varlist pscore bweight mbsmoke_num `covariates' {
        local `var'_t = `var'[`i']
    } 

    // Store information for closest control
    qui gen double pscore_diff = abs(pscore-`pscore_t') if mbsmoke_num==0
    sort pscore_diff, stable
    foreach var of varlist pscore bweight mbsmoke_num `covariates' {
        local `var'_c = `var'[1]
    } 

    // Store information in frame
    frame matched_data_trimmed {
        // Store treated information
        foreach var of varlist pscore bweight mbsmoke_num `covariates' {
            qui replace `var' = ``var'_t' in `j'
        } 
        local ++j

        // Store control information
        foreach var of varlist pscore bweight mbsmoke_num `covariates' {
            qui replace `var' = ``var'_c' in `j'
        } 
        local ++j
    }

    // Remove matched control, and re-sort
    qui drop in 1
    drop pscore_diff
    sort unit_sorted
}

restore



// Calculate standardized mean differences before and after trimming and matching
matrix smd_trimmed = J(14, 2, .)
matrix rownames smd_trimmed = "Married" "Mother_Age" "Father_Age" "Mother_Race" ///
    "Father_Race" "Mother_Edu" "First_Baby" "Months_Last_Birth" "Father_Hisp" ///
    "Mother_Foreign" "Birth_Order" "Prenatal" "Previous_Death" "Low_Birth_Weight"
matrix colnames smd_trimmed = "Unadjusted" "Adjusted"

local row = 1
foreach var of global covariates {
    // Unadjusted (trimmed but not matched)
    quietly calc_smd `var', treat(mbsmoke_num)
    matrix smd_trimmed[`row', 1] = r(smd)
    
    // Adjusted (trimmed AND matched)
    cwf matched_data_trimmed
    quietly calc_smd `var', treat(mbsmoke_num)
    matrix smd_trimmed[`row', 2] = r(smd)
    cwf default
    
    local ++row
}

matrix list smd_trimmed, format(%9.6f)

* ---- Comparing Covariate Balance Before and After Trimming
// Plot with matched and trimmed data
preserve
clear
svmat smd_trimmed, names(col)
gen covariate = ""
gen id = _n
local row = 1
foreach var of global covariates {
    quietly replace covariate = "`var'" in `row'
    local ++row
}

label define cov_labels ///
    1 "Married" 2 "Mother's Age" 3 "Father's Age" 4 "Mother's Race" ///
    5 "Father's Race" 6 "Mother's Education" 7 "First Baby" ///
    8 "Months Since Last Birth" 9 "Father Hispanic" 10 "Mother Foreign Born" ///
    11 "Birth Order" 12 "Prenatal Care" 13 "Previous Child Death" ///
    14 "Low Birth Weight"

label values id cov_labels
twoway ///
    (scatter id Unadjusted, mcolor(blue) msize(large) msymbol(O)) ///
    (scatter id Adjusted, mcolor(red) msize(large) msymbol(O)), ///
    xline(0, lcolor(gray) lpattern(dash)) ///
    ylabel(1(1)14, valuelabel angle(0) labsize(vsmall)) ///
    ytitle("") xtitle("Standardized Mean Differences") ///
    legend(order(1 "Unadjusted" 2 "Adjusted") cols(1) pos(11) ring(0)) ///
    xlabel(, format("%03.1f")) scheme(white_tableau)
    
restore

* ---- Code Call-out 3.3 - Inverse Propensity Score Weighting, Regression and Matching
* Load the dataset
import delimited "data/Millimet_Tchernis_2009.csv", clear

* Rescale GDP to be in 1000s of dollars
replace rgdpch = rgdpch / 1000

* Create the necessary variables
gen rgdpchXareap = rgdpch * areap
gen rgdpchXpolity = rgdpch * polity
gen areapXpolity = areap * polity

* Define covariates and treatment variable
local covariates rgdpch polity areap rgdpchXareap rgdpchXpolity areapXpolity
local treatment gattwto
local outcome co2perc

* ---- Matching-based estimation
logit `treatment' `covariates'
predict pscore, pr

keep if pscore >= 0.05 & pscore <= 0.95

* ---- Matching-based estimation
teffects psmatch (`outcome') (`treatment' `covariates')

* ---- Matching-based estimation
teffects psmatch (`outcome') (`treatment' `covariates'), atet

* ---- Regression-based estimation
* Create covariate × treatment interaction terms (
* Re-scale all variables so that they have mean zero 
foreach var of local covariates {
    sum `var'
    replace `var' = `var' - r(mean)
}

local covariates rgdpch polity areap rgdpchXareap rgdpchXpolity areapXpolity
local treatment gattwto

* Create the list of interaction terms
local interaction_terms
foreach var of local covariates {
    gen `var'_T = `var' * `treatment'
    local interaction_terms `interaction_terms' `var'_T
}

list _all in 1/6

* ---- Regression-based estimation
* Regression-based estimation
reg `outcome' `covariates' `interaction_terms' `treatment'

* Extract the treatment coefficient (equivalent to the ATT coefficient in Python)
display "Treatment coefficient (`treatment'): " _b[`treatment']

* ---- Regression-based estimation
* Regression for untreated individuals only
reg `outcome' `covariates' if `treatment' == 0

* Predict Y0hat for the entire sample using covariates only
predict Y0hat, xb

* ---- Regression-based estimation
* Regression for treated individuals only
reg `outcome' `covariates' if `treatment' == 1

* Predict Y1hat for the entire sample
predict Y1hat, xb

* ---- Regression-based estimation
gen tau_i = Y1hat - Y0hat
sum tau_i
display "ATT (mean tau_i) = " r(mean)

* ---- Regression-based estimation
gen tau_ii = `treatment' * (`outcome' - Y0hat) + (1 - `treatment') * (Y1hat - `outcome')

sum tau_ii
display "Mean tau_i = " r(mean)

* ---- Regression-based estimation
summ tau_i if `treatment' == 1
display "ATT from Regression = " r(mean)

* ---- Inverse Propensity Score Weighting
gen weights = .
replace weights = 1/pscore     if `treatment' == 1
replace weights = 1/(1-pscore) if `treatment' == 0

* Scale weights for visualization (optional)
gen wsize = weights/5

* Scatter plot 
twoway ///
    (scatter co2perc pscore if `treatment'==1 [w=wsize], ///
        mcolor(red%50) msymbol(O) msize(medlarge)) ///
    (scatter co2perc pscore if `treatment'==0 [w=wsize], ///
        mcolor(blue%50) msymbol(O) msize(medlarge)), ///
    legend(order(1 "Treated" 2 "Control") pos(2) ring(0))

* ---- Inverse Propensity Score Weighting
local outcome co2perc
local treatment gattwto

* Y_w
gen Y_w = .
replace Y_w = `outcome'/pscore if `treatment'==1
replace Y_w = `outcome'/(1-pscore) if `treatment'==0

* W_w
gen W_w = .
replace W_w = 1/pscore if `treatment'==1
replace W_w = 1/(1-pscore) if `treatment'==0

* Sumas necesarias
sum Y_w if `treatment'==1
scalar NT = r(sum)

sum Y_w if `treatment'==0
scalar NC = r(sum)

sum W_w if `treatment'==1
scalar DT = r(sum)

sum W_w if `treatment'==0
scalar DC = r(sum)

* ATE
scalar ATE = (NT/DT) - (NC/DC)
display "The ATE is: " ATE

* ---- Inverse Propensity Score Weighting
local outcome co2perc
local treatment gattwto

reg `outcome' `treatment' [aw = weights]

* ---- Inverse Propensity Score Weighting
local outcome co2perc
local treatment gattwto


sum `outcome' [aw = weights] if `treatment' == 1
scalar Y1_mean = r(mean)

sum `outcome' [aw = weights] if `treatment' == 0
scalar Y0_mean = r(mean)

* ATE
scalar ATE = Y1_mean - Y0_mean

display "Control group average is " Y0_mean
display "Treatment group average is " Y1_mean
display "ATE is " ATE

* ---- Inverse Propensity Score Weighting
local outcome co2perc
local treatment gattwto


gen weightsATT = .
replace weightsATT = 1 if `treatment' == 1
replace weightsATT = pscore / (1 - pscore) if `treatment' == 0


gen Y_w_ATT = .
replace Y_w_ATT = `outcome' if `treatment' == 1
replace Y_w_ATT = `outcome' * pscore / (1 - pscore) if `treatment' == 0


sum Y_w_ATT if `treatment' == 1
scalar NT = r(sum)


sum Y_w_ATT if `treatment' == 0
scalar NC = r(sum)

sum weightsATT if `treatment' == 1
scalar DT = r(sum)

sum weightsATT if `treatment' == 0
scalar DC = r(sum)


scalar ATT = (NT/DT) - (NC/DC)
display "The ATT is: " %9.5f ATT

* ---- Inverse Propensity Score Weighting
local outcome co2perc
local treatment gattwto

reg `outcome' `treatment' [aw = weightsATT]

display "ATT (WLS ATT-IPW) = " _b[`treatment']
