* ---- Baselines estimates without regularization
clear all
import delimited "data/Farrell_2015.csv", clear

* ---- Baselines estimates without regularization
// Experimental sample (NSW).
tab treat if nsw == 1

* ---- Baselines estimates without regularization
// Observational sample (PSID).
tab treat if nsw == 0

* ---- Baselines estimates without regularization
reg y treat if nsw == 1, vce(robust)

* ---- Baselines estimates without regularization
* Definition of globals.
local covariates v3-v12
local continuous_interactions v13-v34
local dummy_interactions v35-v48
local polynomials v49-v173

* ---- Baselines estimates without regularization
reg y treat if nsw == 0, vce(robust)

* ---- Baselines estimates without regularization
reg y treat `covariates' `continuous_interactions' `dummy_interactions' `polynomials' if nsw == 0, vce(robust)

* ---- Lasso Selection (with an arbitrary penalty):
* Lasso selection with lambda value of 10. 
lasso linear y `covariates' `continuous_interactions' `dummy_interactions' `polynomials' if nsw == 0, selection(none)
lassoselect lambda = 10

* ---- Lasso Selection (with an arbitrary penalty):
// Lasso selected variables (with an arbitrary penalty of 10).
lassocoef, display(coef, postselection)
return list

* ---- Lasso Selection (with an arbitrary penalty):
// Selecting an arbitrary penalty of 1000 and visualization of the selected variables.
lassoselect lambda = 1000
lassocoef, display(coef, postselection)

* ---- Lasso Selection (with an arbitrary penalty):
// Coefficient paths for each L1 norm.
coefpath, lcolor(purple%50) xunits(lnlambda)

* ---- Choosing \(\lambda\) by Cross-Validation
lasso linear y `covariates' `continuous_interactions' `dummy_interactions' `polynomials' ///
      if nsw == 0, selection(cv) rseed(12131627)
lassocoef, display(coef, postselection)

* ---- Post-Lasso Estimation
// Save selected variables from Lasso above
local selectedVars = e(othervars_sel)

//Incorporate these into an OLS regression along with treat
reg y treat `selectedVars' if nsw == 0, vce(robust)

* ---- Sensitivity to Tuning Choices
lasso linear y `covariates' `continuous_interactions' `dummy_interactions' `polynomials' ///
      if nsw == 0, selection(cv) rseed(121316)

* ---- Sensitivity to Tuning Choices
lasso linear y `covariates' `continuous_interactions' `dummy_interactions' `polynomials' ///
      if nsw == 0, selection(plugin)

* ---- Sensitivity to Tuning Choices
qui lasso linear y `covariates' `continuous_interactions' `dummy_interactions' ///
    `polynomials' if nsw == 0, selection(cv) rseed(12131627)
estimates store cvseed1

qui lasso linear y `covariates' `continuous_interactions' `dummy_interactions' ///
    `polynomials' if nsw == 0, selection(cv) rseed(121316)
estimates store cvseed2

qui lasso linear y `covariates' `continuous_interactions' `dummy_interactions' ///
    `polynomials' if nsw == 0, selection(plugin)
estimates store plugin

lassocoef cvseed1 cvseed2 plugin

* ---- Ridge Regressions
// Ridge regularization (with cross-validation penalties).
elasticnet linear y treat `covariates' `continuous_interactions' `dummy_interactions' `polynomials' if nsw == 0, selection(cv) rseed(1234) alpha(0)

* ---- Ridge Regressions
coefpath, xunits(lnlambda) lcolor(red%50)

* ---- Ridge Regressions
elasticnet linear y treat  `covariates' `continuous_interactions' `dummy_interactions' ///
    `polynomials' if nsw == 0,

* ---- Ridge Regressions
qui lasso linear y treat `covariates' `continuous_interactions' `dummy_interactions' ///
    `polynomials' if nsw == 0, selection(cv) rseed(12131627)
estimates store lasso

qui elasticnet linear y treat `covariates' `continuous_interactions' ///
    `dummy_interactions' `polynomials' if nsw == 0, selection(cv) rseed(12131627) alpha(0)
estimates store ridge 

qui elasticnet linear y treat `covariates' `continuous_interactions' ///
    `dummy_interactions' `polynomials' if nsw == 0, selection(cv) rseed(12131627)
estimates store elasticnet

lassogof lasso ridge elasticnet, postselection

* ---- Introduction
clear all 
set more off

use "data/Belloni_et_al_2014", clear
sum lpc* if year>=85 & year<=97

* ---- Introduction
qui {
  // Drop DC 
  drop if statenum == 9 

  // Drop years not used 
  drop if year < 85 | year > 97 

  // Normalized trend variable 
  gen trend = (year - 85)/12 

  tsset statenum year 

  // Generate variables for LASSO 
  replace xxincome = xxincome/100 
  replace xxpover  = xxpover/100 
  replace xxafdc15 = xxafdc15/10000 
  replace xxbeer   = xxbeer/100 

  // Define baseline dependent variables
  local xx      xxprison xxpolice xxunemp xxincome xxpover xxafdc15 xxgunlaw xxbeer

  // Differences and squared differences
  local Dxx 
  local Dxx2 
  foreach x of local xx { 
      gen D`x'  = D.`x' 
      gen D`x'2 = D`x'^2 

      local Dxx  `Dxx'  D`x'
      local Dxx2 `Dxx2' D`x'2
  } 

  // Difference interactions
  local DxxInt
  foreach var1 of varlist `Dxx' {
      foreach var2 of varlist `Dxx' {
    // Only iterate up to cross terms, then break out of loop
          if `"`var2'"'==`"`var1'"' break
          else {
              gen `var1'X`var2' = `var1'*`var2'
              local DxxInt `DxxInt' `var1'X`var2'
          }
      }
  }

  // Lags and squared lags
  local Lxx
  local Lxx2
  foreach x of local xx { 
      gen L`x'  = L.`x' 
      gen L`x'2 = L`x'^2

      local Lxx  `Lxx'  L`x'
      local Lxx2 `Lxx2' L`x'2
  } 

  // Means and squared means
  local Mxx 
  local Mxx2
  foreach x of local xx { 
      bys statenum: egen M`x' = mean(`x') 
      gen M`x'2 = M`x'^2

      local Mxx  `Mxx'  M`x'
      local Mxx2 `Mxx2' M`x'2
  } 

  // Initial Levels and squared initial levels
  local xx0 
  local xx02
  foreach x of local xx { 
      by statenum: gen `x'0 = `x'[1] 
      gen `x'02 = `x'0^2

      local xx0  `xx0'  `x'0
      local xx02 `xx02' `x'02
  } 

  // Initial Differences and squared initial differences
  local Dxx0
  local Dxx02
  foreach x of local Dxx { 
      by statenum: gen `x'0 = `x'[2] 
      gen `x'02 = `x'0^2 

      local Dxx0  `Dxx0'  `x'0
      local Dxx02 `Dxx02' `x'02
  } 


  // Interactions with trends 
  local inputs `Dxx' `Dxx2' `DxxInt' `Lxx' `Lxx2' `Mxx' `Mxx2' `xx0' `xx02' `Dxx0' `Dxx02'
  local intT
  foreach x of varlist `inputs' {
      gen `x'Xt  = `x'*trend
      gen `x'Xt2 = `x'*trend^2
      local intT `intT' `x'Xt `x'Xt2
  }

  // Specific controls for outcomes
  foreach name in viol prop murd {
      gen D`name'               = D.efa`name'  
      by statenum: gen `name'0  = efa`name'[1] 
      by statenum: gen D`name'0 = D`name'[2] 
      gen `name'02              = `name'0^2 
      gen D`name'02             = D`name'0^2 
      gen `name'0Xt             = `name'0*trend 
      gen `name'0Xt2            = `name'0*(trend^2) 
      gen `name'02Xt            = `name'02*trend 
      gen `name'02Xt2           = `name'02*(trend^2) 
      gen D`name'0Xt            = D`name'0*trend 
      gen D`name'0Xt2           = D`name'0*(trend^2) 
      gen D`name'02Xt           = D`name'02*trend 
      gen D`name'02Xt2          = D`name'02*(trend^2) 

      local c`name'  `name'0 `name'0Xt `name'0Xt2 `name'02 `name'02Xt `name'02Xt2 D`name'0 D`name'0Xt D`name'0Xt2 D`name'02 D`name'02Xt D`name'02Xt2

      // Generate all set of variables
      local All`name' `c`name'' `inputs' `intT'

  }

  // Differenced outcomes 
  gen Dyviol = D.lpc_viol 
  gen Dyprop = D.lpc_prop 
  gen Dymurd = D.lpc_murd 
}

* ---- Introduction
tab year, gen(_year)

eststo m_first_diff:   reg Dyviol Dviol           _year3-_year13, cluster(statenum)
eststo m_controls: qui reg Dyviol Dviol `Allviol' _year3-_year13, cluster(statenum)

esttab m_first_diff m_controls, keep(Dviol)  se(3) b(3)

* ---- Post Double Selection Lasso
qui lasso linear Dyviol (_year3-_year13) `Allviol', selection(plugin) 
local v1 `e(othervars_sel)'
lassocoef

* ---- Post Double Selection Lasso
qui lasso linear Dviol (_year3-_year13) `Allviol', selection(plugin) 
local v2 `e(othervars_sel)'
lassocoef

* ---- Post Double Selection Lasso
eststo m_postdouble: reg Dyviol Dviol `v1' `v2' _year3-_year13, cluster(statenum)

* ---- Post Double Selection Lasso
dsregress Dyviol Dviol, controls((_year3-_year13) `Allviol')  cluster(statenum)

lassoinfo

* ---- Double-debiased Machine Learning
set seed 121316
//Split sample into 10 equal parts for cross-fitting
splitsample, generate(split) nsplit(10)

// generate empty variables for residualized measures
gen Ytilde = .
gen Dtilde = .

foreach fold of numlist 1(1)10 {
    // Predict relevant variables for outcome using all data not in fold
    qui lasso linear Dyviol (_year3-_year13) `Allviol' if split!=`fold', selection(plugin) 
    qui reg Dyviol `e(allvars_sel)' if split!=`fold'
    // Residualize outcome using data *in* fold
    predict Ytilde`fold' if split==`fold', resid
    replace Ytilde = Ytilde`fold' if split==`fold'

    // Predict relevant variables for treatment using all data not in fold
    qui lasso linear Dviol (_year3-_year13) `Allviol' if split!=`fold', selection(plugin) 
    qui reg Dviol `e(allvars_sel)' if split!=`fold'
    // Residualize outcome using data *in* fold
    predict Dtilde`fold' if split==`fold', resid
    replace Dtilde = Dtilde`fold' if split==`fold'
}

* ---- Double-debiased Machine Learning
reg Ytilde Dtilde, cluster(statenum)

* ---- Double-debiased Machine Learning
xporegress Dyviol Dviol, controls((_year3-_year13) `Allviol')  cluster(statenum)

* ---- Double-debiased Machine Learning
xporegress Dyviol Dviol, controls((_year3-_year13) `Allviol')  cluster(statenum) selection(cv) rseed(121316)

* ---- Bringing things together
estimates clear
foreach crime in viol prop murd {
    qui {
        eststo: reg Dy`crime' D`crime' _year3-_year13, cluster(statenum)
        eststo: reg Dy`crime' D`crime' `All`crime'' _year3-_year13, cluster(statenum)  
        eststo: dsregress Dy`crime' D`crime', controls((_year3-_year13) `All`crime'')  cluster(statenum)
        eststo: xporegress Dy`crime' D`crime', controls((_year3-_year13) `All`crime'')  cluster(statenum) 
        eststo: xporegress Dy`crime' D`crime', controls((_year3-_year13) `All`crime'')  cluster(statenum) selection(cv) rseed(121316) 
    }
    dis "Displaying output for outcome: `crime' crime"
    esttab est1 est2 est3 est4 est5, keep(D`crime') se(2) b(2) compress star(* 0.1 ** 0.05 *** 0.01)
    estimates clear
}

* ---- Code Call Out 9.4: Causal Trees with an RCT
clear all 
set more off

use "data/Oreopoulos_2011.dta", clear
count

* ---- Code Call Out 9.4: Causal Trees with an RCT
tab canadian_name

* ---- Code Call Out 9.4: Causal Trees with an RCT
// Define variable lists
global y_var callback
global D_var canadian_name
global X_var "female ba_quality extracurricular_skills language_skills ma same_exp exp_highquality reference accreditation legal"

// Create Y, D, and X variables
gen Y = callback * 100
gen D = canadian_name

* ---- Code Call Out 9.4: Causal Trees with an RCT
local X_with_D canadian_name female ba_quality extracurricular_skills language_skills ma same_exp exp_highquality reference accreditation legal 

// Run OLS regression of Y on all covariates and treatment
regress Y `X_with_D', robust

* ---- Code Call Out 9.4: Causal Trees with an RCT
// Create interaction terms
gen canadian_name_female = female * canadian_name
gen canadian_name_BA     = ba_quality * canadian_name

// Add interaction terms to the variable list
local X_with_D_interact canadian_name canadian_name_female canadian_name_BA female ba_quality extracurricular_skills language_skills ma same_exp exp_highquality reference accreditation legal 

// Run OLS regression of Y on all covariates, treatment, and interactions
regress Y `X_with_D_interact', robust

* ---- Code Call Out 9.4: Causal Trees with an RCT
// Causal Forest analysis using CATE command
local X_var "female i.ba_quality extracurricular_skills language_skills ma same_exp exp_highquality reference accreditation legal"

// Estimate individual treatment effects (IATE) using random forest
cate po (Y `X_var') (D), rseed(123) tmethod(lasso) omethod(lasso) 

// Store the individual treatment effect estimates along with standard errors of effect predictions
cap drop tau* 
predict tau_hat, iate
predict tau_se, stdp

// Generate 95% CIs
gen tau_ci_lower = tau_hat + invnormal(0.025)*tau_se
gen tau_ci_upper = tau_hat + invnormal(0.975)*tau_se

// Display summary statistics of individual treatment effects
summarize tau_hat tau_ci_lower tau_ci_upper

* ---- Code Call Out 9.4: Causal Trees with an RCT
// Visualize the distribution of individual treatment effects
qui summarize tau_hat
local ate_mean = r(mean)
twoway (histogram tau_hat, bins(30) frequency fcolor(ltblue%80) lcolor(navy%80)) ///
       (scatteri 0 `ate_mean' 1600 `ate_mean', recast(line) lcolor(red) lwidth(thick) lpattern(dash)), ///
       xtitle("Estimated Treatment Effect (percentage points)") ///
       ytitle("Frequency") ///
       legend(order(2 "Average Treatment Effect") position(1) ring(0))

* ---- Code Call Out 9.4: Causal Trees with an RCT
cap drop index sorted_index
gen index = _n
sort tau_hat
gen sorted_index = _n

// Create the ordered effects plot
twoway (rcap tau_ci_lower tau_ci_upper sorted_index, lcolor(orange_red%5) lwidth(vthin)) ///
       (scatter tau_hat sorted_index, mcolor(navy) msize(vsmall) msymbol(circle_hollow)), ///
       xtitle("Data Point Index (Ordered by Effect Size)") ///
       ytitle("{&Delta} Callback Rate") ///
       legend(off) ///
       scheme(s2color) ///
       graphregion(color(white)) ///
       plotregion(margin(medium)) ///
       ylabel(, grid glcolor(gs14) glwidth(vthin)) ///
       xlabel(, grid glcolor(gs14) glwidth(vthin))

* ---- Code Call Out 9.4: Causal Trees with an RCT
// Analyze heterogeneity by bachelor's degree quality
// First, estimate GATE by ba_quality groups
cate, group(ba_quality) reestimate 

// Create overlapping histograms by BA quality
twoway (histogram tau_hat if ba_quality == 1, barwidth(1) frequency ///
        fcolor(red%50) lcolor(red) lwidth(thin)) ///
       (histogram tau_hat if ba_quality == 0, barwidth(1) frequency ///
        fcolor(blue%50) lcolor(blue) lwidth(thin)), ///
       xtitle("Treatment Effect (percentage points)") ///
       ytitle("Frequency") ///
       legend(order(1 "High BA Quality" 2 "Low BA Quality") ///
              position(1) ring(0) rows(2)) ///
       scheme(s2color) ///
       graphregion(color(white))

* ---- Simple summary measures
estat projection

* ---- Feature Importance and SHAP Values
set scheme white

// local for features
local X_var "female ba_quality extracurricular_skills language_skills ma same_exp exp_highquality reference accreditation legal"

// Start up h2o with "init h2o" (Stata 19)
h2o init
keep tau_hat `X_var'

// Put data into h2o 
_h2oframe put tau_hat `X_var', into(tauframe) current replace 
_h2oframe describe

// fit Random Forest predicting tauhat from X
h2oml rfregress tau_hat `X_var', cv(10) h2orseed(123)

// SHAP beeswarm
h2omlgraph shapsummary, top(5) title("")
