* ---- Code Call-out 6.1: Non-parametric estimation procedures
clear
set seed 121316
set obs 500

gen x = -3 + (_n - 1) * (6 / 499)
gen eps = rnormal(0, 0.1)
gen y = sin(x) + eps

twoway scatter y x, ///
    msize(small) ///
    xlabel(-3(1)3, format(%3.0f)) ///
    ylabel(-1.5(0.5)1.5, format(%3.1f)) ///
    title("Simulated data") ///
    subtitle("y = sin(x) + ε,  ε ~ N(0, 0.1)")

* ---- Bandwidth and Kernel Choices
// Rectangle (Uniform)
kdensity y, kernel(rectangle) gen(d_unif d_y_unif) n(500)

// Triangle (Triangular)
kdensity y, kernel(triangle)  gen(d_tri d_y_tri)   n(500)

//  Gaussian (Normal)
kdensity y, kernel(gaussian)  gen(d_norm d_y_norm) n(500)

// Epanechnikov
kdensity y, kernel(epan)      gen(d_epan d_y_epan) n(500)


twoway ///
  (line d_y_unif d_unif, lcolor(red) lwidth(thick)) ///
  (line d_y_tri  d_tri , lcolor(purple) lwidth(thick)) ///
  (line d_y_norm d_norm, lcolor(navy) lwidth(thick)) ///
  (line d_y_epan d_epan, lcolor(cyan) lwidth(thick)) ///
  , legend(order(1 "Uniform" 2 "Triangle" 3 "Normal" 4 "Epanechnikov") ///
           position(6) ring(0) cols(2)) ///
    title("Kernel density estimations") ///
    subtitle("with different kernel functions") ///
    xlabel(, grid) ylabel(, grid) ///
    xtitle("Density") ytitle("y")

* ---- Bandwidth and Kernel Choices
kdensity y, kernel(triangle) gen(d_opt d_y_opt) n(500)

// Bandwidth 0.1
kdensity y, kernel(triangle) bwidth(0.1) gen(d_01 d_y_01) n(500)

// Bandwidth 0.2
kdensity y, kernel(triangle) bwidth(0.2) gen(d_02 d_y_02) n(500)

// Bandwidth 0.4
kdensity y, kernel(triangle) bwidth(0.4) gen(d_04 d_y_04) n(500)

// Bandwidth 0.8
kdensity y, kernel(triangle) bwidth(0.8) gen(d_08 d_y_08) n(500)

twoway ///
  (line d_y_opt d_opt, lcolor(purple) lwidth(thick)) ///
  (line d_y_01 d_01, lcolor(red) lwidth(thick)) ///
  (line d_y_02 d_02, lcolor(navy) lwidth(thick)) ///
  (line d_y_04 d_04, lcolor(forest_green) lwidth(thick)) ///
  (line d_y_08 d_08, lcolor(magenta) lwidth(thick)) ///
  , legend(order(1 "Optimal" 2 "0.1" 3 "0.2" 4 "0.4" 5 "0.8") ///
           position(6) ring(0) cols(2)) ///
    title("Kernel density estimations") ///
    subtitle("with different bandwidth for triangular kernel") ///
    xlabel(, grid) ylabel(, grid) ///
    xtitle("Density") ytitle("y")

* ---- Local Linear and Nadaraya-Watson Estimation
// NW Triangle (Nadaraya-Watson con kernel triangular)
lpoly y x, kernel(triangle) gen(x_nw_t y_nw_t) nograph n(500)

// NW Epanechnikov
lpoly y x, kernel(epan) gen(x_nw_e y_nw_e) nograph n(500)

// LLR Triangle (Regresión local lineal con kernel triangular)
lpoly y x, kernel(triangle) degree(1) gen(x_llr_t y_llr_t) nograph n(500)

// LLR Epanechnikov
lpoly y x, kernel(epan) degree(1) gen(x_llr_e y_llr_e) nograph n(500)

* ---- Local Linear and Nadaraya-Watson Estimation
twoway ///
  (scatter y x, msymbol(o) msize(vsmall) lcolor(gs8)) ///
  (line y_nw_t x_nw_t, lcolor(red) lwidth(thick)) ///
  (line y_nw_e x_nw_e, lcolor(cyan) lwidth(thick)) ///
  (line y_llr_t x_llr_t, lcolor(purple) lwidth(thick)) ///
  (line y_llr_e x_llr_e, lcolor(forest_green) lwidth(thick)) ///
  , legend(order(2 "NW Triangle" 3 "NW Epanechnikov" 4 "LLR Triangle" 5 "LLR Epanechnikov") ///
           position(6) ring(0) cols(2)) ///
    title("Non-parametric regressions") ///
    subtitle("with different methods") ///
    xtitle("x") ///
    ytitle("y = sin(x) + ε,  ε ~ N(0, 0.1)")

* ---- Local Linear and Nadaraya-Watson Estimation
*! fig-cap: "Non-parametric fits (NW and LLR) with difference bandwidths"

// NW con kernel triangular y bw = 0.25
lpoly y x, kernel(triangle) bwidth(0.25) gen(x_nw025 y_nw025) nograph n(500)

// NW con bw = 0.5
lpoly y x, kernel(triangle) bwidth(0.5) gen(x_nw05 y_nw05) nograph n(500)

// LLR con bw = 0.25
lpoly y x, kernel(triangle) bwidth(0.25) degree(1) gen(x_ll025 y_ll025) nograph n(500)

// LLR con bw = 0.5
lpoly y x, kernel(triangle) bwidth(0.5) degree(1) gen(x_ll05 y_ll05) nograph n(500)

twoway ///
  (scatter y x, msymbol(o) msize(vsmall) lcolor(gs8)) ///
  (line y_nw025 x_nw025, lcolor(red) lwidth(thick)) ///
  (line y_nw05 x_nw05, lcolor(cyan) lwidth(thick)) ///
  (line y_ll025 x_ll025, lcolor(forest_green) lwidth(thick)) ///
  (line y_ll05 x_ll05, lcolor(blue) lwidth(thick)) ///
  , legend(order(2 "0.25 (NW)" 3 "0.5 (NW)" 4 "0.25 (LL)" 5 "0.5 (LL)") ///
           position(6) ring(0) cols(2)) ///
    xtitle("x") ///
    ytitle("y = sin(x) + ε,  ε ~ N(0, 0.1)")

* ---- Examining the implications for regression-discontinuity estimation
*! fig-cap: ""Simulated data with a discontinuity"

clear
set obs 500
set seed 121316

gen x = -3 + (_n - 1) * (6 / 499)
gen eps = rnormal(0, 0.1)
gen y = sin(x) + eps

replace y = y + 1 if x > 0

twoway ///
  (scatter y x, msize(small) mcolor(black)) ///
  , ///
  xline(0, lcolor(red) lpattern(dash) lwidth(medthick)) ///
  xscale(range(-3 3)) ///
  xlabel(-3(1)3) ///
  yscale(range(-1.5 2.5)) ///
  ylabel(-1.5(.5)2.5) ///
  legend(off)

* ---- Examining the implications for regression-discontinuity estimation
*! fig-cap: "Local non-parametric fits on either side of the cut-off"

// NW left
lpoly y x if x<=0, kernel(triangle) gen(x_nw_l y_nw_l) nograph n(500)

// NW right
lpoly y x if x > 0, kernel(triangle) gen(x_nw_r y_nw_r) nograph n(500)

// LLR left
lpoly y x if x <= 0, kernel(triangle) degree(1) gen(x_ll_l y_ll_l) nograph n(500)

// LLR right
lpoly y x if x > 0, kernel(triangle) degree(1) gen(x_ll_r y_ll_r) nograph n(500)

twoway ///
  (scatter y x, mcolor(black) msize(vsmall)) ///
  (line y_nw_l x_nw_l, lcolor(blue) lwidth(thick)) ///
  (line y_nw_r x_nw_r, lcolor(blue) lwidth(thick)) ///
  (line y_ll_l x_ll_l, lcolor(forest_green) lwidth(thick)) ///
  (line y_ll_r x_ll_r, lcolor(forest_green) lwidth(thick)) ///
  , xline(0, lcolor(red) lpattern(dash) lwidth(medthick)) ///
    xlabel(-3(1)3) ///
    ylabel(-1.5(.5)2.5) ///
    xscale(range(-3 3)) ///
    yscale(range(-1.5 2.5)) ///
    legend(order(2 "NW" 4 "LLR") position(6) cols(2))

* ---- Examining the implications for regression-discontinuity estimation
drop y_* x_*

* ---- Examining the implications for regression-discontinuity estimation
local Nsim = 1000
local pars kernel(epan) bwidth(0.25)

forvalues i = 1/`Nsim' {
    drop eps y

    gen eps = rnormal(0, 0.1)
    gen y = sin(x) + (x > 0) + eps

    //NW-left
    lpoly y x if x <= 0, `pars' gen(x_t y_nw_l_`i') nograph n(500)
    drop x_t

    //NW-right
    lpoly y x if x > 0 , `pars' gen(x_t y_nw_r_`i') nograph n(500)
    drop x_t

    //LLR-left
    lpoly y x if x <= 0, `pars' degree(1) gen(x_t y_ll_l_`i') nograph n(500)
    if `i'<`Nsim' drop x_t
    else rename x_t x_fit_l

    //LLR-right
    lpoly y x if x > 0 , `pars' degree(1) gen(x_t y_ll_r_`i') nograph n(500)
    if `i'<`Nsim' drop x_t
    else rename x_t x_fit_r
}

* ---- Examining the implications for regression-discontinuity estimation
egen p2_5_nw_l  = rowpctile(y_nw_l_*), p(2.5)
egen p2_5_nw_r  = rowpctile(y_nw_r_*), p(2.5)
egen p97_5_nw_l = rowpctile(y_nw_l_*), p(97.5)
egen p97_5_nw_r = rowpctile(y_nw_r_*), p(97.5)

egen p2_5_ll_l  = rowpctile(y_ll_l_*), p(2.5)
egen p2_5_ll_r  = rowpctile(y_ll_r_*), p(2.5)
egen p97_5_ll_l = rowpctile(y_ll_l_*), p(97.5)
egen p97_5_ll_r = rowpctile(y_ll_r_*), p(97.5)

* ---- Examining the implications for regression-discontinuity estimation
*! fig-cap: "Confidence Intervals for NW and LLR"

twoway ///
    (line p2_5_nw_l  x_fit_l, lpattern(dash) lcolor(blue)) ///
    (line p97_5_nw_l x_fit_l, lpattern(dash) lcolor(blue)) ///
    (line p2_5_nw_r  x_fit_r, lpattern(dash) lcolor(blue)) ///
    (line p97_5_nw_r x_fit_r, lpattern(dash) lcolor(blue)) ///
    (function sin(x) + (x > 0), range(-3 -0.001) lcolor(black) lwidth(medthick)) ///
    (function sin(x) + (x > 0), range(0.001 3)   lcolor(black) lwidth(medthick)), ///
    xline(0, lcolor(red) lpattern(dash)) ///
    legend(order(1 "95% CI" 5 "DGP") pos(6)) ///
    xscale(range(-3 3)) xlabel(-3(1)3) ///
    yscale(range(-1.5 2.5)) ylabel(-1.5(.5)2.5) ///
    title("Nadaraya-Watson Regression") name(nw_plot, replace)

twoway ///
    (line p2_5_ll_l  x_fit_l, lpattern(dash) lcolor(blue)) ///
    (line p97_5_ll_l x_fit_l, lpattern(dash) lcolor(blue)) ///
    (line p2_5_ll_r  x_fit_r, lpattern(dash) lcolor(blue)) ///
    (line p97_5_ll_r x_fit_r, lpattern(dash) lcolor(blue)) ///
    (function sin(x) + (x > 0), range(-3 -0.001) lcolor(black) lwidth(medthick)) ///
    (function sin(x) + (x > 0), range(0.001 3)   lcolor(black) lwidth(medthick)), ///
    xline(0, lcolor(red) lpattern(dash)) ///
    legend(order(1 "95% CI" 5 "DGP") pos(6)) ///
    xscale(range(-3 3)) xlabel(-3(1)3) ///
    yscale(range(-1.5 2.5)) ylabel(-1.5(.5)2.5) ///
    title("Local Linear Regression") name(llr_plot, replace)


graph combine nw_plot llr_plot, row(1)

* ---- Examining the implications for regression-discontinuity estimation
*! fig-cap: "Confidence Intervals with Zoom: NW vs LLR"
local cl if x_fit_l>=-0.5
local cr if x_fit_r<0.5
local lopts lcolor(black) lwidth(medthick) lpattern(dash)

twoway ///
    (line p2_5_nw_l  x_fit_l `cl', lpattern(dash) lcolor(blue)) ///
    (line p97_5_nw_l x_fit_l `cl', lpattern(dash) lcolor(blue)) ///
    (line p2_5_nw_r  x_fit_r `cr', lpattern(dash) lcolor(blue)) ///
    (line p97_5_nw_r x_fit_r `cr', lpattern(dash) lcolor(blue)) ///
    (function sin(x) + (x > 0), range(-0.5 -0.001) `lopts') ///
    (function sin(x) + (x > 0), range(0.001 0.5)   `lopts'), ///
    xline(0, lcolor(red) lpattern(dash)) ///
    legend(order(1 "95% CI" 5 "DGP") pos(6)) ///
    xscale(range(-0.5 0.5)) xlabel(-0.5(0.1)0.5) ///
    title("Nadaraya-Watson Regression (zoom)") name(nw_plot, replace)

twoway ///
    (line p2_5_ll_l  x_fit_l `cl', lpattern(dash) lcolor(blue)) ///
    (line p97_5_ll_l x_fit_l `cl', lpattern(dash) lcolor(blue)) ///
    (line p2_5_ll_r  x_fit_r `cr', lpattern(dash) lcolor(blue)) ///
    (line p97_5_ll_r x_fit_r `cr', lpattern(dash) lcolor(blue)) ///
    (function sin(x) + (x > 0), range(-0.5 -0.001) `lopts') ///
    (function sin(x) + (x > 0), range(0.001 0.5)   `lopts'), ///
    xline(0, lcolor(red) lpattern(dash)) ///
    legend(order(1 "95% CI" 5 "DGP") pos(6)) ///
    xscale(range(-0.5 0.5)) xlabel(-0.5(0.1)0.5) ///
    title("Local Linear Regression (zoom)") name(llr_plot, replace)

graph combine nw_plot llr_plot, row(1)

* ---- Code Call-out 6.2: Implementing regression discontinuity estimators
use "data/Hansen_2015.dta", clear

// Create the dummy variable 'dui'
gen dui = (bac1 >= 0.08)

histogram bac1, bin(100) start(0)       ///
    color(ltblue) frequency             ///
    xtitle("BAC")                       ///
    ytitle("Frequency")                 ///
    title("BAC histogram")              ///
    subtitle("Figure 1, Hansen (2015)") ///
    xline(0.08 0.15, lwidth(thick) lpattern(dash) lcolor(red))

* ---- Code Call-out 6.2: Implementing regression discontinuity estimators
// Plot the relationship between BAC1 and DUI
twoway scatter dui bac1, msize(vsmall) mlcolor(gs8) ///
         xline(0.08, lpattern(dash) lcolor(red))    ///
         xlabel(0 "0" 0.08 "0.08" 0.16 "0.16")      ///
         ylabel(0 "0" 1 "1") ytitle("DUI")          ///
         xtitle("Blood Alcohol Concentration")      ///
         legend(off)

* ---- Code Call-out 6.2: Implementing regression discontinuity estimators
// Adjust the variable `bac1` by subtracting 0.08 to center it around the DUI threshold
replace bac1 = bac1 - 0.08

// Run the regression discontinuity design (RDD) using the rdrobust command
// Using a uniform kernel to get sharp RD estimates at the threshold (0)
rdrobust recidivism bac1, kernel(uniform)

// Store the coefficient from rdrobust in a local for easy reference
local coef_rdrobust_value = _b[RD_Estimate]

* ---- Code Call-out 6.2: Implementing regression discontinuity estimators
// Generate a separate control for running variable * above
gen bacXabove = bac1*dui
// Run a manual OLS regression of recidivism on DUI status, centered BAC, and the interaction term within the RD bandwidth
// This filters observations within the left and right bandwidths calculated by rdrobust (`e(h_l)` and `e(h_r)`)
reg recidivism dui bac1 bacXabove
gen y_below = _b[_cons] + _b[bac1]*bac1 if bac1<0
gen y_above = (_b[_cons] + _b[dui]) + ///
              (_b[bac1] + _b[bacXabove])*bac1 if bac1>0

sort bac1
twoway line y_below bac1 if bac1<0, lcolor(black) lpattern(solid)   ///
||     line y_above bac1 if bac1>0 & bac1<0.1, lcolor(black)        /// 
lpattern(solid) xline(0, lcolor(red) lwidth(thick))                 /// 
legend(off) ytitle("Predicted Recidivism") ylabel(, format(%05.3f)) /// 
xtitle("Normalised Blood Alcohol Content") xlabel(, format(%05.3f))

* ---- Code Call-out 6.2: Implementing regression discontinuity estimators
* Run a manual OLS regression of recidivism on DUI status, centered BAC, and the interaction term within the RD bandwidth
* This filters observations within the left and right bandwidths calculated by rdrobust (`e(h_l)` and `e(h_r)`)
rdrobust recidivism bac1, kernel(uniform)
reg recidivism dui bac1 c.bac1#dui if bac1 > -e(h_l) & bac1 < e(h_r)

* Store the coefficient of the `dui` variable from the manual regression in a local macro
local coef_manual = _b[dui]

* Display the results for comparison
* Show the rdrobust coefficient (calculated with controls) and the manually calculated coefficient for `dui`
dis "rdrobust coefficient with controls: `coef_rdrobust_value'"
dis "Manual coefficient with controls: `coef_manual'"

* ---- Code Call-out 6.2: Implementing regression discontinuity estimators
* Re-run rdrobust, however now with (default) triangular kernel density
rdrobust recidivism bac1
local lower = 0-e(h_l)
local upper = 0+e(h_r)
local coef_rdrobust_triangle = _b[RD_Estimate]

dis "Our estimation bandwidth is from `lower' to `upper'"
dis "Our RD Robust coefficient is `coef_rdrobust_triangle'"

* ---- Code Call-out 6.2: Implementing regression discontinuity estimators
* Generate weights
gen K = e(h_l)-abs(bac1)
replace K = . if K<0

sort bac1
twoway line K bac1 if bac1>=-0.05 & bac1<=0.05,   ///
xtitle("Blood Alcohol Content (recentred)")       ///
ytitle("Kernel Weight") lwidth(thick) lcolor(red)

* ---- Code Call-out 6.2: Implementing regression discontinuity estimators
//Estimate the "manual" RD, weighting by the kernel
reg recidivism dui bac1 c.bac1#dui [pw=K]
local coef_manual_triangle = _b[dui]

dis "rdrobust triangular kernel: "%08.7f `coef_rdrobust_triangle'
dis "manual triangular kernel  : "%08.7f `coef_manual_triangle'

* ---- Code Call-out 6.2: Implementing regression discontinuity estimators
// generate quadratic fit
gen bac_sq = bac1*bac1
// generate quadratic fit for right-hand side 
gen bac_sqXabove = bac_sq*dui

* ---- Code Call-out 6.2: Implementing regression discontinuity estimators
// Run rdrobust with quadratic fit (and uniform kernel for simplicity)
rdrobust recidivism bac1, p(2) kernel(uniform)

// Manually replicate this estimate
reg recidivism dui bac1 bacXabove bac_sq bac_sqXabove if bac1 > -e(h_l) & bac1 < e(h_r)

* ---- Code Call-out 6.3: Fuzzy RDD, First Stages, and Reduced Forms
// Clean the environment
clear all
set more off

// Load data
use "data/Angrist_Lavy_1999.dta", clear

* ---- Code Call-out 6.3: Fuzzy RDD, First Stages, and Reduced Forms
preserve
collapse avgverb classize, by(c_size)
twoway line classize c_size, xline(39 79) ytitle("Class size") xtitle("Cohort size")
restore

* ---- Estimating the “First Stage”
//Implement rdrobust with default settings (cut-off=40)
rdrobust classize c_size, c(40) 

//Extract coefficient for the first step
local coef_first_stage = e(tau_cl)

//Extract the optimal bandwidth
local bandwidth_fs = e(h_l)
display `bandwidth_fs'

* ---- Estimating the “First Stage”
//Visualise the discontinuity in class size at 40 students
rdplot classize c_size, c(40) ///
   graph_options(title("") xtitle("Enrollment") ytitle("Class size") ///
   legend(off) scheme(plotplainblind))

* ---- Estimating the Reduced Form
//Implement rdrobust with default settings (cut-off=40)
rdrobust avgverb c_size, c(40) h(`bandwidth_fs')

//Extract coefficient and from the reduced form model
local coef_reduced_form = e(tau_cl)

* ---- Estimating the Reduced Form
rdplot avgverb c_size, c(40) p(3) ///
   graph_options(title("") xtitle("Enrollment") ///
   ytitle("Test scores Verbal (reading scores)") ///
   legend(off) scheme(plotplainblind))

* ---- Putting things together
//Run Fuzzy RD
rdrobust avgverb c_size, c(40) fuzzy(classize) h(`bandwidth_fs')

//Now compare with ratio of previously generated point estimates
local manual_RDF = `coef_reduced_form' / `coef_first_stage' 
display as text "Fuzzy RD (Manual) Estimate: " as result %9.3f `manual_RDF'

* ---- Working with the Optimal Bandwidth
//Estimate Fuzzy RD for optimal bandwidth
rdrobust avgverb c_size, c(40) fuzzy(classize) 
local fuzzy_bandwidth = e(h_l)

//Estimate reduced form with this bandwidth
rdrobust avgverb c_size, c(40) h(`fuzzy_bandwidth') 
local RF = e(tau_cl)

//Estimate first stage with this bandwidth
rdrobust classize c_size, c(40) h(`fuzzy_bandwidth') 
local FS = e(tau_cl)

//Compare with automatic implementation
dis "Fuzzy RD (Manual) Estimate is:" %9.3f `RF'/`FS'

* ---- Code Call-out 6.4: Manipulation and balance tests in RDD
// Load the dataset and generate the "norm" variable based on the 2003 API score
use "data/Holden_2016.dta", clear

//Keep primary schools, and generate norm as the normalised (mean 0) running variable
keep if stype == "E"
gen norm = api_rank - 643

// Generate normalised scores for reading and math
egen z_mathscore = std(mathscore)
egen z_readscore = std(readingscore)

// Generate average score
egen average_score = rowmean(z_mathscore z_readscore)

* ---- Tests of Balance of the Running Variable
// Generate a histogram of the running variable "norm" to inspect distribution around the cutoff
histogram norm, bin(50) freq ///
    xtitle("Normalized API Score (norm)") ytitle("Frequency") ///
    title("Histogram of Norm Variable Around Cutoff")

* ---- Tests of Balance of the Running Variable
// Run McCrary test to check for manipulation around the cutoff
rddensity norm if year>2004, plot
qui: graph export figures/RDdensitybooks.png, replace

* ---- Tests of Balance of the Running Variable
preserve
keep if year>2004
// Run McCrary test with binomial tests
rddensity norm, plot bino_w(2)
restore

* ---- Tests of Covariate Balance
//Run rdrobust with main outcome
rdrobust average_score norm if year>2004, scalepar(-10)

* ---- Tests of Covariate Balance
local covars average_score total pct_hi pct_wh ///
             pct_other fte_t fte_a fte_p classsize

* ---- Tests of Covariate Balance
//Make a frame to store key results
frame create rd_balance

//Change to this new frame and generate variables to store test output
cwf rd_balance
set obs 9
gen variable = ""
gen mean     = .
gen RDest    = .
gen LB       = .
gen UB       = .

//Change back to main frame with data
cwf default

//Loop through each covariate, implementing rdrobust
local i = 1
foreach covar of local covars {
    //Sum variable and save mean
    qui sum `covar' if year<2004
    local mean = r(mean)
    
    //Implement rdrobust
    qui rdrobust `covar' norm if year<2004, scalepar(-1)
    dis "RD estimate for variable `covar' is: " _b[RD_Estimate]
    //Save key points in the results dataframe
    cwf rd_balance 
    qui replace variable = "`covar'"    in `i'
    qui replace mean     = `mean'     in `i'
    qui replace RDest    = e(tau_cl)  in `i'
    qui replace LB       = e(ci_l_rb) in `i'
    qui replace UB       = e(ci_r_rb) in `i'
    // Iterate i so we can store next result in next line
    local ++i

    //Change back to main frame
    cwf default
}

* ---- Tests of Covariate Balance
cwf rd_balance
list
cwf default

* ---- A Donut Regression Discontinuity
//Run rdrobust with main outcome
rdrobust average_score norm if year>2004&abs(norm)>2, scalepar(-1)

* ---- A Donut Regression Discontinuity
//Generate variables to hold results
qui gen RDest  = .
qui gen RD_LB  = .
qui gen RD_UB  = .
qui gen radius = .

local i = 1
foreach r of numlist 0(1)6 {
    //Run donut RD
    qui rdrobust average_score norm if year>2004&abs(norm)>`r', scalepar(-1)
    //Save output
    qui replace RDest  = e(tau_cl) in `i'
    qui replace RD_LB  = e(ci_l_rb) in `i'
    qui replace RD_UB  = e(ci_r_rb) in `i'
    qui replace radius = `r' in `i'
    local ++i
}
twoway scatter RDest radius                    ///
  ||   rcap RD_LB RD_UB radius,                ///
  ytitle("Estimated Test Score Effect")        ///
  xtitle("Radius of donut hole")               ///
  legend(order(1 "Point Estimate" 2 "95% CI")  ///
         pos(1) ring(0)) yline(0, lcolor(red)) ///
  ylabel(, format(%03.1f))
