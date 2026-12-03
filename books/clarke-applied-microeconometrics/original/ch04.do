* ---- Code Call-out 4.1: Wild cluster bootstrap implementation
import delimited "data/Porter_Serra_2020.csv", clear

* ---- Code Call-out 4.1: Wild cluster bootstrap implementation
keep if female == 1
reg econmajor yr_2016 treatment_class treat2016 female_prof instate freshman american acumgpa gradeprinciples small_class, cluster(class_fe2)

* ---- Code Call-out 4.1: Wild cluster bootstrap implementation
scalar beta3_hat = _b["treat2016"]
scalar se_beta3_hat = _se["treat2016"]
scalar t_beta3_hat = _b["treat2016"] / _se["treat2016"]
predict eps_hat, resid

* ---- Code Call-out 4.1: Wild cluster bootstrap implementation
reg econmajor yr_2016 treatment_class female_prof instate freshman american acumgpa gradeprinciples small_class, cluster(class_fe2)
matrix LPM_r = e(b)
predict eps_tilde, resid

* ---- Code Call-out 4.1: Wild cluster bootstrap implementation
* Global macro for setting bootstrap amount of replications
global B = 999

* Matrix to store iterations results
matrix WildClusterBootstrap = J($B, 3, .)
matrix colnames WildClusterBootstrap = "beta3" "se_beta3" "t_stat"

* Keep relevant variables
keep econmajor yr_2016 treatment_class treat2016 female_prof instate freshman american acumgpa gradeprinciples small_class class_fe2 eps_tilde

* Store them in a data frame
frame put *, into(b_sample)

* ---- Code Call-out 4.1: Wild cluster bootstrap implementation
// Keep cluster variable
keep class_fe2

// Keep unique values
duplicates drop

// Assign this values into a new dataframe
frame put *, into(clusters)

// Activate the clusters dataframe
frame change clusters

// Generate a random -1 or 1 for each cluster
gen ag = cond(runiform() < 0.5, -1, 1)

// Activate the bootstrap sample dataframe
frame change b_sample

// Link with the clusters dataframe
frlink m:1 class_fe2, frame(clusters)

// Join the cluster "Rademacher" weight information
frget ag, from(cluster)

* ---- Code Call-out 4.1: Wild cluster bootstrap implementation
gen berrors = eps_tilde * ag

* ---- Code Call-out 4.1: Wild cluster bootstrap implementation
gen beconmajor = LPM_r[1, 10] + LPM_r[1, 1] * yr_2016 + LPM_r[1, 2] * treatment_class + LPM_r[1, 3] * female_prof + LPM_r[1, 4] * instate + LPM_r[1, 5] * freshman + LPM_r[1, 6] * american + LPM_r[1, 7] * acumgpa + LPM_r[1, 8] * gradeprinciples + LPM_r[1, 9] * small_class + berrors

* ---- Code Call-out 4.1: Wild cluster bootstrap implementation
reg beconmajor yr_2016 treatment_class treat2016 female_prof instate freshman american acumgpa gradeprinciples small_class, cluster(class_fe2)

* ---- Code Call-out 4.1: Wild cluster bootstrap implementation
matrix define WildClusterBootstrap[1,1] = _b["treat2016"]
matrix define WildClusterBootstrap[1,2] = _se["treat2016"]
matrix define WildClusterBootstrap[1,3] = _b["treat2016"] / _se["treat2016"]

* ---- Code Call-out 4.1: Wild cluster bootstrap implementation
forvalues b = 2/$B {
    quietly {
        drop beconmajor berrors ag clusters
        frame change clusters
        drop ag
        gen ag = cond(runiform() < 0.5, -1, 1)
        frame change b_sample
        frlink m:1 class_fe2, frame(clusters)
        frget ag, from(clusters)
        gen berrors = eps_tilde * ag
        gen beconmajor = LPM_r[1, 10] + LPM_r[1, 1] * yr_2016 + ///
                     LPM_r[1, 2] * treatment_class + LPM_r[1, 3] * female_prof + ///
                     LPM_r[1, 4] * instate + LPM_r[1, 5] * freshman + ///
                     LPM_r[1, 6] * american + LPM_r[1, 7] * acumgpa + ///
                     LPM_r[1, 8] * gradeprinciples + LPM_r[1, 9] * small_class + berrors
        reg beconmajor yr_2016 treatment_class treat2016 female_prof instate freshman ///
            american acumgpa gradeprinciples small_class, cluster(class_fe2)
        matrix define WildClusterBootstrap[`b',1] = _b["treat2016"]
        matrix define WildClusterBootstrap[`b',2] = _se["treat2016"]
        matrix define WildClusterBootstrap[`b',3] = _b["treat2016"] / _se["treat2016"]
    }
}

* ---- Code Call-out 4.1: Wild cluster bootstrap implementation
clear
svmat WildClusterBootstrap, names(col)
histogram t_stat, bin(20) scheme(plottig) color(blue*2)

* ---- Code Call-out 4.1: Wild cluster bootstrap implementation
gen aux = abs(t_stat) > abs(t_beta3_hat)
sum aux
scalar pval = r(mean)
di "The p-value is: " round(pval, 0.001)

* ---- Code Call-out 4.1: Wild cluster bootstrap implementation
import delimited "data/Porter_Serra_2020.csv", clear
keep if female == 1
reg econmajor yr_2016 treatment_class treat2016 female_prof instate freshman american acumgpa gradeprinciples small_class, cluster(class_fe2)
boottest treat2016, reps(999) weight(webb) bootcluster(class_fe2) nograph

* ---- Code Call-out 4.1: Wild cluster bootstrap implementation
reg econmajor yr_2016 treatment_class treat2016 female_prof instate freshman american acumgpa gradeprinciples small_class, vce(bootstrap, reps(999) cluster(class_fe2))

* ---- Code call-out 4.2: Exploring the Two-way Fixed Effect Model and Parameter Decompositions
clear all
set obs 30
gen obs  = _n
gen unit = ceil(obs/10)
bys unit: gen year = _n+1999
list in 1/5

* ---- Code call-out 4.2: Exploring the Two-way Fixed Effect Model and Parameter Decompositions
gen treat = 2006 if unit==2
replace treat = 2003 if unit==3
gen time = year - treat
gen post = time>=0 & time!=.
replace treat = 0 if treat==.
replace time  = 0 if time==.
replace post  = 0 if post==.
list in 1/5

* ---- Code call-out 4.2: Exploring the Two-way Fixed Effect Model and Parameter Decompositions
gen y1 = 2 + (year - 2000) * 0.2 + 1 * unit + 1 * post * unit + 0 * post * unit * time
list in 1/5

* ---- Code call-out 4.2: Exploring the Two-way Fixed Effect Model and Parameter Decompositions
gen y2 = 2 + (year - 2000) * 0.2 + 1 * unit + 1 * post * unit + 0.45 * post * unit * time
list in 1/5

* ---- Code call-out 4.2: Exploring the Two-way Fixed Effect Model and Parameter Decompositions
twoway connected y1 year if unit == 1, msymbol(Oh) mcolor(black) lcolor(black) || connected y1 year if unit == 2, msymbol(O) mcolor(black) lcolor(black) || connected y1 year if unit == 3, msymbol(Sh) mcolor(black) lcolor(black) ||, ytitle("Outcome Variable") xtitle("Time") title("(a) Simple Decomposition", position(6)) legend(off) scheme(plottig) xline(2002, lpattern(dash) lcolor(red)) xline(2005, lpattern(dash) lcolor(red)) name(PanelA, replace) nodraw
twoway connected y2 year if unit == 1, msymbol(Oh) mcolor(black) lcolor(black) || connected y2 year if unit == 2, msymbol(O) mcolor(black) lcolor(black) || connected y2 year if unit == 3, msymbol(Sh) mcolor(black) lcolor(black) ||, ytitle("Outcome Variable") xtitle("Time") title("(b) Decomposition with trends", position(6)) legend(off) scheme(plottig) xline(2002, lpattern(dash) lcolor(red)) xline(2005, lpattern(dash) lcolor(red)) name(PanelB, replace) nodraw
graph combine PanelA PanelB, rows(1) scheme(plottig)

* ---- The Two-way Fixed Effect Estimator
qui reg y1 i.unit i.year post
di as text "The parameter estimates by two-way fixed effects regression for the case 1 is: " _b[post]
qui reg y2 i.unit i.year post
di as text "The parameter estimates by two-way fixed effects regression for the case 2 is: " _b[post]

* ---- (a) Simple Decomposition
twoway connected y1 year if unit == 1, msymbol(Oh) mcolor(black) lcolor(black) || connected y1 year if unit == 2, msymbol(O) mcolor(black%20) lcolor(black%20) || connected y1 year if unit == 3, msymbol(Sh) mcolor(black) lcolor(black) ||, ytitle("Outcome Variable") xtitle("Time") title("A. Early Group v/s Untreated Group") legend(off) scheme(plottig) xline(2002, lpattern(dash) lcolor(red)) xline(2005, lpattern(dash) lcolor(red)) name(PanelA, replace) nodraw
twoway connected y1 year if unit == 1, msymbol(Oh) mcolor(black) lcolor(black) || connected y1 year if unit == 2, msymbol(O) mcolor(black) lcolor(black) || connected y1 year if unit == 3, msymbol(Sh) mcolor(black%20) lcolor(black%20) ||, ytitle("Outcome Variable") xtitle("Time") title("B. Later Group v/s Untreated Group") legend(off) scheme(plottig) xline(2002, lpattern(dash) lcolor(red)) xline(2005, lpattern(dash) lcolor(red)) name(PanelB, replace) nodraw
twoway connected y1 year if unit == 1 & year <= 2005, msymbol(Oh) mcolor(black%20) lcolor(black%20) || connected y1 year if unit == 2 & year <= 2005, msymbol(O) mcolor(black) lcolor(black) || connected y1 year if unit == 3 & year <= 2005, msymbol(Sh) mcolor(black) lcolor(black) ||, ytitle("Outcome Variable") xtitle("Time") title("C. Early Group v/s Later Group Before 2006") legend(off) scheme(plottig) xline(2002, lpattern(dash) lcolor(red)) xline(2005, lpattern(dash) lcolor(red)) xlabel(2000(2)2010) name(PanelC, replace) nodraw
twoway connected y1 year if unit == 1 & year >= 2003, msymbol(Oh) mcolor(black%20) lcolor(black%20) || connected y1 year if unit == 2 & year >= 2003, msymbol(O) mcolor(black) lcolor(black) || connected y1 year if unit == 3 & year >= 2003, msymbol(Sh) mcolor(black) lcolor(black) ||, ytitle("Outcome Variable") xtitle("Time") title("D. Early Group v/s Later Group After 2003") legend(off) scheme(plottig) xline(2002, lpattern(dash) lcolor(red)) xline(2005, lpattern(dash) lcolor(red)) xlabel(2000(2)2010) name(PanelD, replace) nodraw
graph combine PanelA PanelB PanelC PanelD, scheme(plottig)

* ---- A. Early Group v/s Untreated Group
qui sum y1 if unit == 3 & post == 1
scalar y1treatmeanpost = r(mean)
qui sum y1 if unit == 3 & post == 0
scalar y1treatmeanpre = r(mean)
scalar dify1treat = y1treatmeanpost - y1treatmeanpre
qui sum y1 if unit == 1 & year >= 2003
scalar y1controlmeanpost = r(mean)
qui sum y1 if unit == 1 & year < 2003
scalar y1controlmeanpre = r(mean)
scalar dify1control = y1controlmeanpost - y1controlmeanpre
di as result round(dify1treat - dify1control, 0.01)

* ---- A. Early Group v/s Untreated Group
gen post2003 = (year >= 2003)
reg y1 i.post2003 i.unit i.post2003#i.unit if unit != 2

* ---- A. Early Group v/s Untreated Group
reg y1 post i.year i.unit if unit != 2

* ---- A. Early Group v/s Untreated Group
scalar bku = _b[post]

* ---- B. Later Group v/s Untreated Group
qui sum y1 if unit == 2 & post == 1
scalar y1treatmeanpost = r(mean)
qui sum y1 if unit == 2 & post == 0
scalar y1treatmeanpre = r(mean)
scalar dify1treat = y1treatmeanpost - y1treatmeanpre
qui sum y1 if unit == 1 & year >= 2006
scalar y1controlmeanpost = r(mean)
qui sum y1 if unit == 1 & year < 2006
scalar y1controlmeanpre = r(mean)
scalar dify1control = y1controlmeanpost - y1controlmeanpre
scalar blu = dify1treat - dify1control
di as result round(blu, 0.01)

* ---- C. Early Group v/s Later Group Before 2006
reg y1 post i.year i.unit if unit != 1 & year < 2006
scalar bklk = _b[post]
di round(bklk, 0.01)

* ---- D. Early Group v/s Later Group After 2003
reg y1 post i.year i.unit if unit != 1 & year > 2002
scalar bkll = _b[post]
di round(bkll, 0.01)

* ---- Weights
scalar nk = 1/3
scalar nl = 1/3
scalar nu = 1/3

* ---- Weights
qui sum post if unit == 3
scalar Dk = r(mean)
qui sum post if unit == 2
scalar Dl = r(mean)

* ---- Weights
qui sum post if unit == 3
scalar Dk = r(mean)
qui sum post if unit == 2
scalar Dl = r(mean)
scalar VkU = 0.5*0.5*(Dk)*(1-Dk)
scalar VlU = 0.5*0.5*(Dl)*(1-Dl)
scalar Vklk = 0.5*0.5*((Dk-Dl)/(1-Dl))*((1-Dk)/(1-Dl))
scalar Vkll = 0.5*0.5*(Dl/Dk)*((Dk-Dl)/(Dk))
qui reg post i.unit i.year
predict residuals, residuals
gen residuals2 = residuals^2
qui sum residuals2
scalar VD = r(mean)

* ---- Weights
scalar wkU = ((nk + nu)^2*VkU)/VD
di wkU
scalar wlU = ((nl + nu)^2*VlU)/VD
di wlU
scalar wklk = (((nk + nl)*(1-Dl))^2*Vklk)/VD
di wklk
scalar wkll = (((nk + nl)*Dk)^2*Vkll)/VD
di wkll

* ---- Weights
scalar tau = wkU * bku + wlU * blu + wklk * bklk + wkll * bkll
di tau

* ---- (b) Decomposition with trends
twoway connected y2 year if unit == 1, msymbol(Oh) mcolor(black) lcolor(black) || connected y2 year if unit == 2, msymbol(O) mcolor(black%20) lcolor(black%20) || connected y2 year if unit == 3, msymbol(Sh) mcolor(black) lcolor(black) ||, ytitle("Outcome Variable") xtitle("Time") title("A. Early Group v/s Untreated Group") legend(off) scheme(plottig) xline(2002, lpattern(dash) lcolor(red)) xline(2005, lpattern(dash) lcolor(red)) name(PanelA, replace) nodraw
twoway connected y2 year if unit == 1, msymbol(Oh) mcolor(black) lcolor(black) || connected y2 year if unit == 2, msymbol(O) mcolor(black) lcolor(black) || connected y2 year if unit == 3, msymbol(Sh) mcolor(black%20) lcolor(black%20) ||, ytitle("Outcome Variable") xtitle("Time") title("B. Later Group v/s Untreated Group") legend(off) scheme(plottig) xline(2002, lpattern(dash) lcolor(red)) xline(2005, lpattern(dash) lcolor(red)) name(PanelB, replace) nodraw
twoway connected y2 year if unit == 1 & year <= 2005, msymbol(Oh) mcolor(black%20) lcolor(black%20) || connected y2 year if unit == 2 & year <= 2005, msymbol(O) mcolor(black) lcolor(black) || connected y2 year if unit == 3 & year <= 2005, msymbol(Sh) mcolor(black) lcolor(black) ||, ytitle("Outcome Variable") xtitle("Time") title("C. Early Group v/s Later Group Before 2006") legend(off) scheme(plottig) xline(2002, lpattern(dash) lcolor(red)) xline(2005, lpattern(dash) lcolor(red)) xlabel(2000(2)2010) name(PanelC, replace) nodraw
twoway connected y2 year if unit == 1 & year >= 2003, msymbol(Oh) mcolor(black%20) lcolor(black%20) || connected y2 year if unit == 2 & year >= 2003, msymbol(O) mcolor(black) lcolor(black) || connected y2 year if unit == 3 & year >= 2003, msymbol(Sh) mcolor(black) lcolor(black) ||, ytitle("Outcome Variable") xtitle("Time") title("D. Early Group v/s Later Group After 2003") legend(off) scheme(plottig) xline(2002, lpattern(dash) lcolor(red)) xline(2005, lpattern(dash) lcolor(red)) xlabel(2000(2)2010) name(PanelD, replace) nodraw
graph combine PanelA PanelB PanelC PanelD, scheme(plottig)

* ---- (b) Decomposition with trends
drop residuals residuals2

* 2x2 DD Regressions for betas
qui reg y2 post i.year i.unit if unit != 2
scalar bku = _b[post]
qui reg y2 post i.year i.unit if unit != 3
scalar blu = _b[post]
qui reg y2 post i.year i.unit if unit != 1 & year < 2006
scalar bklk = _b[post]
qui reg y2 post i.year i.unit if unit != 1 & year > 2002
scalar bkll = _b[post]
* Share of time treated
qui sum post if unit == 3
scalar Dk = r(mean)
qui sum post if unit == 2
scalar Dl = r(mean)
* How much treatment varies
scalar VkU = 0.5*0.5*(Dk)*(1-Dk)
scalar VlU = 0.5*0.5*(Dl)*(1-Dl)
scalar Vklk = 0.5*0.5*((Dk-Dl)/(1-Dl))*((1-Dk)/(1-Dl))
scalar Vkll = 0.5*0.5*(Dl/Dk)*((Dk-Dl)/(Dk))
qui reg post i.unit i.year
predict residuals, residuals
gen residuals2 = residuals^2
qui sum residuals2
scalar VD = r(mean)
* Share of sample
scalar nk = 1/3
scalar nl = 1/3
scalar nu = 1/3
* Weights
scalar wkU = ((nk + nu)^2*VkU)/VD
di wkU
scalar wlU = ((nl + nu)^2*VlU)/VD
di wlU
scalar wklk = (((nk + nl)*(1-Dl))^2*Vklk)/VD
di wklk
scalar wkll = (((nk + nl)*Dk)^2*Vkll)/VD
di wkll
* Tau
scalar tau = wkU * bku + wlU * blu + wklk * bklk + wkll * bkll
di tau

* ---- Chaisemartin and D’Haultfœuille (2020)’s Procedure
gen y1_c = 2 + (year - 2000) * 0.2 + 1 * unit + 0 * post * unit + 0 * post * unit * (time)

* ---- Chaisemartin and D’Haultfœuille (2020)’s Procedure
line y1 y1_c year if unit == 2, scheme(plottig) ytitle("Y") xtitle("Year") lwidth(thick thick) lpattern(solid dash) lcolor(blue red) legend(off) text(7 2007 "Y(1)" 5 2007 "Y(0)") title("(a) Unit 2 Outcome and Counterfactual", position(6)) name(unit2, replace) nodraw
line y1 y1_c year if unit == 3, scheme(plottig) ytitle("Y") xtitle("Year") lwidth(thick thick) lpattern(solid dash) lcolor(blue red) legend(off) text(9 2007 "Y(1)" 6 2007 "Y(0)") title("(b) Unit 3 Outcome and Counterfactual", position(6)) name(unit3, replace) nodraw
graph combine unit2 unit3, rows(1) scheme(plottig)

* ---- Chaisemartin and D’Haultfœuille (2020)’s Procedure
gen Delta_st = y1 - y1_c if post == 1
list y1 y1_c unit year Delta_st if post == 1

* ---- Chaisemartin and D’Haultfœuille (2020)’s Procedure
quietly{
reg post i.unit i.year
predict eps_st, residuals
replace eps_st = . if post != 1
sum eps_st
gen w_st = eps_st / r(sum)
format w_st %8.7f
}
list y1 y1_c unit year Delta_st w_st if post == 1, sepby(unit)

* ---- Chaisemartin and D’Haultfœuille (2020)’s Procedure
gen Delta_times_w = Delta_st * w_st
sum Delta_times_w
di "de Chaisemartin and D'Haultfoeuille's decomposition returns an estimates of: " r(sum)

* ---- Chaisemartin and D’Haultfœuille (2020)’s Procedure
gen y2_c = 2 + (year - 2000) * 0.2 + 1 * unit + 0 * post * unit + 0 * post * unit * (time)
gen Delta_st2 = y2 - y2_c if post == 1
list y2 y2_c unit year Delta_st2 w_st if post == 1, sepby(unit)

* ---- Chaisemartin and D’Haultfœuille (2020)’s Procedure
gen Delta_times_w2 = Delta_st2 * w_st
sum Delta_times_w2
di "de Chaisemartin and Xavier D'Haultfoeuille's decomposition returns an estimates of: " r(sum)

* ---- Code call-out 4.3(a): Event study and Interaction-weighted Estimators
import delimited "data/Stevenson_Wolfers_2006.csv", clear
count
list in 1/5

* ---- Code call-out 4.3(a): Event study and Interaction-weighted Estimators
gen timeToTreat = year - _nfd
list year _nfd timeToTreat in 1/10, sep(10)

* ---- Panel Event Study Model
levelsof timeToTreat

* ---- Panel Event Study Model
levelsof timeToTreat, local(RelTimes)
foreach i of local RelTimes{
    if `i' < 0 local num = abs(`i')
    if `i' < 0 gen Lead`num' = (timeToTreat == `i')
    if `i' >= 0 gen Lag`i' = (timeToTreat == `i')
}

* ---- Panel Event Study Model
reghdfe asmrs Lead21-Lead2 Lag* pcinc asmrh cases, absorb(stfips year) vce(cluster stfips)

* ---- Panel Event Study Model
// Create matrix to store estimates
matrix params = J(49, 3, .)
matrix colnames params = "Time" "Estimate" "SE"

// Retrieve time to treatment
levelsof timeToTreat, local(RelTimes)
local row = 0
foreach i of local RelTimes{
    local ++row
    local num = abs(`i')
    matrix define params[`row', 1] = `i'
    if `i' <  -1 matrix define params[`row', 2] = _b[Lead`num']
    if `i' <  -1 matrix define params[`row', 3] = _se[Lead`num']
    if `i' == -1 matrix define params[`row', 2] = 0
    if `i' == -1 matrix define params[`row', 3] = 0
    if `i' >= 0  matrix define params[`row', 2] = _b[Lag`num']
    if `i' >= 0  matrix define params[`row', 3] = _se[Lag`num']
}

// Change data frame to store plot data
frame create plot_df
frame change plot_df
svmat params, names(col) 

// Generate CI
gen UpperCI = Estimate + invnormal(0.975) * SE
gen LowerCI = Estimate + invnormal(0.025) * SE

// Plot
serrbar Estimate SE Time, scale(1.96) scheme(plottig) xline(-1, lcolor(black) lpattern(solid)) yline(0, lcolor(red) lpattern(solid)) ytitle("Suicides per 1m Women") xtitle(Time)

* ---- Interaction-weighted Estimator
frame change default
levelsof _nfd, local(Cohorts)
foreach i of local Cohorts{
    gen E`i' = (_nfd == `i')
}

* ---- Interaction-weighted Estimator
foreach e of varlist E* {
    foreach l of varlist Lead21-Lead2 Lag* {
        gen CATT_`e'_`l' = `e' * `l'
    }
}

* ---- Interaction-weighted Estimator
foreach CATT of varlist CATT* {
    qui sum `CATT'
    if r(mean) == 0 drop `CATT'
}

* ---- Interaction-weighted Estimator
qui reghdfe asmrs CATT* pcinc asmrh cases, absorb(stfips year) vce(cluster stfips)

* ---- Interaction-weighted Estimator
matrix A = r(table)[1..9,1..5]
matrix list A

* ---- Interaction-weighted Estimator
// Get unique cohorts and relative times
levelsof _nfd, local(Cohorts)
local n_cohorts = r(r)
levelsof timeToTreat, local(RelTimes)
local n_reltime = r(r)

// Create matrix to store estimates
matrix deltas = J(`n_reltime', `n_cohorts', .)
matrix rownames deltas = `RelTimes'
matrix colnames deltas = `Cohorts'

// Retrieve estimates
local col = 0
foreach e of varlist E*{
    local col = `col' + 1
    local row = 0
    foreach l of varlist Lead* Lag*{
        local row = `row' + 1
        if "`l'" == "Lead1" matrix deltas[`row', `col'] = 0
        cap matrix deltas[`row', `col'] = _b[CATT_`e'_`l']
        if _rc != 111 matrix deltas[`row', `col'] = _b[CATT_`e'_`l']
    }
}

// Display the matrix
matlist deltas, format(%04.1f)

* ---- Interaction-weighted Estimator
// Get unique cohorts and relative times
levelsof _nfd, local(Cohorts)
local n_cohorts = r(r)
levelsof timeToTreat, local(RelTimes)
local n_reltime = r(r)

// Create matrix to store estimates
matrix w1 = J(`n_reltime', `n_cohorts', .)
matrix rownames w1 = `RelTimes'
matrix colnames w1 = `Cohorts'

// Retrieve estimates
local col = 0
foreach e of varlist E*{
    local col = `col' + 1
    qui reg `e' Lead21-Lead2 Lag*, nocons
    local row = 0
    foreach l of varlist Lead* Lag*{
        local row = `row' + 1
        if "`l'" == "Lead1" matrix w1[`row', `col'] = 0
        if "`l'" == "Lead1" continue
        cap matrix w1[`row', `col'] = _b[`l']
        if _rc != 111 matrix w1[`row', `col'] = _b[`l']
        if w1[`row', `col'] == 0  matrix w1[`row', `col'] = .
    }
}

* ---- Interaction-weighted Estimator
matrix ws = w1
matlist ws, format(%4.2f)

* ---- Interaction-weighted Estimator
// Get unique cohorts and time to treatment
levelsof timeToTreat, local(RelTimes)
local n_reltime = r(r)
levelsof _nfd
local n_cohorts = r(r)

// Create matrix to store IW estimates
matrix coefs = J(`n_reltime', 1, .)
matrix rownames coefs = `RelTimes'

// Retrieve IW estimates
local row = 0
foreach l of varlist Lead* Lag*{
    local row = `row' + 1
    if "`l'" == "Lead1" matrix coefs[`row', 1] = 0
    if "`l'" == "Lead1" continue
    local suma = 0
    forvalues i = 1/`n_cohorts'{
        if deltas[`row', `i'] == . continue
        local suma = `suma' + deltas[`row', `i'] * ws[`row', `i']
    }
    matrix coefs[`row', 1] = `suma'
}

// Display IW estimates
matlist coefs, format(%4.2f)

* ---- Interaction-weighted Estimator
// Control units indicator variable
gen control = (_nfd == .)

// EventStudyInteract estimation
eventstudyinteract asmrs Lead21-Lead2 Lag*, cohort(_nfd) control_cohort(control) absorb(i.stfips i.year) covariates(pcinc asmrh cases) vce(cluster stfips)

// Store in matrix
matrix IW = (e(b_iw)[1, 1..20], 0, e(b_iw)[1, 21..48])'
matrix coefs = coefs, IW
matrix colnames coefs = "Manual" "EventStudyInteract"

// Display matrix
matlist coefs, format(%4.2f)

* ---- Interaction-weighted Estimator
// Data frame for plot
frame change plot_df

// Include IW estimates and keep only one column
svmat coefs, names(col)
rename EventStudyInteract IW
drop Manual

// Matrix to store IW estimates variance
matrix IW_SE = (vecdiag(e(V_iw)[1..20,1..20]), 0, vecdiag(e(V_iw)[21..48,21..48]))'
matrix colnames IW_SE = "IW_SE"

// Include IW estimates standard erros in dataset
svmat IW_SE, names(col)
replace IW_SE = sqrt(IW_SE)

// Generate CI and move time
gen IW_UpperCI = IW + invnormal(0.975) * IW_SE
gen IW_LowerCI = IW + invnormal(0.025) * IW_SE
gen IW_Time = Time + 0.4

// Graph
twoway rcap UpperCI LowerCI Time, lcolor(black) ///
||     rcap IW_UpperCI IW_LowerCI IW_Time, lcolor(blue) ///
||     scatter Estimate Time, mcolor(black) ///
||     scatter IW IW_Time, mcolor(blue) ///
scheme(plottig) xline(-1, lcolor(black) lpattern(solid)) yline(0, lcolor(red) lpattern(solid)) ytitle("Suicides per 1m Women") xtitle(Time) legend(off)

* ---- Code Call-Out 4.3(b): Alternative time-varying treatment effects
import delimited "data/Stevenson_Wolfers_2006.csv", clear
destring _nfd, replace force

* ---- Sun and Abraham (2021)’s Event Study Analogue
// Generate relative time to treatment
gen timeToTreat = year - _nfd

// Create leads and lags (start at -6, go to +15)
gen Lead6 = timeToTreat<=-6
foreach l of numlist 5(-1)2 {
    gen Lead`l' = timeToTreat==-`l'
}
foreach l of numlist 0(1)14 {
    gen Lag`l'  = timeToTreat==`l'
}
gen Lag15  = timeToTreat>=15&timeToTreat!=.

// Generate control group identifier
gen control = (_nfd == .)

// Estimate S&A
qui eventstudyinteract asmrs Lead* Lag*, cohort(_nfd) ///
control_cohort(control) absorb(i.stfips i.year) ///               
vce(cluster stfips)

* ---- Sun and Abraham (2021)’s Event Study Analogue
* Store estimates
matrix SA_b = (e(b_iw)[1,1..5], 0, e(b_iw)[1,6..21])'
matrix SA_v = (vecdiag(e(V_iw)[1..5,1..5]), 0, vecdiag(e(V_iw)[6..21,6..21]))'
matrix SA = (SA_b, SA_v)
matrix colnames SA = "SA_b" "SA_v"

* ---- Chaisemartin and D’Haultfœuille (2020)’s Event Study Analogue
// Estimate
did_multiplegt_dyn asmrs stfips year post, effects(15) placebo(6) ///
 cluster(stfips)

* ---- Chaisemartin and D’Haultfœuille (2020)’s Event Study Analogue
// Store
matrix dCDH = J(22, 2, .)
matrix colnames dCDH = "dCDH_b" "dCDH_v"
local rowcounter = 0
forvalues i = -6/15{
    local rowcounter = `rowcounter' + 1
    if `i' < 0 local ename "Placebo_`=abs(`i')'"
    if `i' >= 0 local ename "Effect_`i'"
    matrix define dCDH[`rowcounter', 1] = e(estimates)["`ename'",1]
    matrix define dCDH[`rowcounter', 2] = e(variances)["`ename'",1]
}

* ---- Callaway and Sant’Anna (2021)’s Event Study Analogue
// Prepare data
gen _nfd2 = _nfd
replace _nfd2 = 0 if _nfd == .

// Estimate
csdid asmrs, ivar(stfips) time(year) gvar(_nfd2) notyet

// Store
estat event, window(-6 15)

* ---- Callaway and Sant’Anna (2021)’s Event Study Analogue
matrix CS_b = r(bb)'
matrix CS_v = vecdiag(r(vv))'
matrix CS = (CS_b, CS_v)
matrix colnames CS = "CS_b" "CS_v"

* ---- Borusyak, Jaravel, and Spiess (2024)’s Event Study Analogue
// Estimate
did_imputation asmrs stfips year _nfd, horizons(0/15) pretrends(6)

* ---- Borusyak, Jaravel, and Spiess (2024)’s Event Study Analogue
* Store
matrix BJS = J(22, 2, .)
matrix colnames BJS = "BJS_b" "BJS_v"
local rowcounter = 0
forvalues i = -6/15{
    local rowcounter = `rowcounter' + 1
    if `i' < 0 local ename "pre`=abs(`i')'"
    if `i' >= 0 local ename "tau`i'"
    matrix define BJS[`rowcounter', 1] = e(b)[1,"`ename'"]
    matrix define BJS[`rowcounter', 2] = e(V)["`ename'","`ename'"]
}

* ---- Bringing things together and visualising all estimates
// Clear Memory
clear

// Set observations
set obs 22

// Generate time to treatment
gen time = _n - 7

// Assign stored estimates and variances
svmat SA, names(col)
svmat dCDH, names(col)
svmat CS, names(col)
svmat BJS, names(col)

// Create lower and upper bounds for convidence intervals
foreach estimator in SA dCDH CS BJS{
    gen `estimator'_UpperCI = `estimator'_b + invnormal(0.975) * sqrt(`estimator'_v)
    gen `estimator'_LowerCI = `estimator'_b + invnormal(0.025) * sqrt(`estimator'_v)
}

// Displace times
gen SA_time = time - 0.2
gen dCDH_time = time - 0.1
gen CS_time = time + 0.1
gen BJS_time = time + 0.2

// Plot all
twoway rcap SA_UpperCI SA_LowerCI SA_time, lcolor(cranberry) ///
 ||     rcap dCDH_UpperCI dCDH_LowerCI dCDH_time, lcolor(navy) ///
 ||     rcap CS_UpperCI CS_LowerCI CS_time, lcolor(forest_green) ///
 ||     rcap BJS_UpperCI BJS_LowerCI BJS_time, lcolor(dkorange) ///
 ||     scatter SA_b SA_time, msymbol(O) mcolor(cranberry) ///
 ||     scatter dCDH_b dCDH_time, msymbol(Dh) mcolor(navy) ///
 ||     scatter CS_b CS_time, msymbol(Th) mcolor(forest_green) ///
 ||     scatter BJS_b BJS_time, msymbol(Sh) mcolor(dkorange) ///
 scheme(plottig) xline(-1, lcolor(red) lpattern(dash)) ///
 yline(0, lcolor(black) lpattern(solid)) ytitle("ATT") xtitle("Time To Treatment") ///
 title("Event study estimators in Stevenson & Wolfers (2006)", size(medlarge)) ///
 legend(order(5 "Sun & Abraham" 6 "de Chaisemartin & D'Haultfoeuille" ///
 7 "Callaway & Sant'Anna" 8 "Borusyak et al.") rows(2) pos(6))

* ---- Code call-out 4.4: Synthetic control, difference-in-differences, and synthetic difference-in-differences
use "data/Abadie_et_al_2010.dta", clear
describe

* ---- Code call-out 4.4: Synthetic control, difference-in-differences, and synthetic difference-in-differences
// Set the data as panel data with 'state' as the panel unit and 'year' as the time variable
tsset state year

synth cigsale cigsale(1970) cigsale(1971) cigsale(1972) cigsale(1973) ///
              cigsale(1974) cigsale(1975) cigsale(1976) cigsale(1977) ///
              cigsale(1978) cigsale(1979) cigsale(1980) cigsale(1981) ///
              cigsale(1982) cigsale(1983) cigsale(1984) cigsale(1985) ///
              cigsale(1986) cigsale(1987) cigsale(1988),              ///
   trunit(3) trperiod(1989) keep(synth_results) replace

* ---- Code call-out 4.4: Synthetic control, difference-in-differences, and synthetic difference-in-differences
use synth_results.dta, clear
tsset _time

// Create the graph with a dotted line at the treatment period
set scheme plotplainblind
twoway tsline _Y_treated _Y_synthetic, lcolor(blue red) lwidth(thick thick) ///
    legend(order(1 "California" 2 "Synthetic California") pos(1) ring(0))   ///
    xline(1989)  ytitle("Cigarette Sales") xtitle("Year")

* ---- Code call-out 4.4: Synthetic control, difference-in-differences, and synthetic difference-in-differences
gen treated = state==3&year>=1989
decode state, gen(statename)
set scheme plotplainblind

sdid cigsale statename year treated, method(sdid) vce(placebo) ///
graph g1on g1_opt(ylabel(-110(20)50) xtitle("")) ///
g2_opt(ylabel(0(25)150) ytitle("Packs per capita"))

* ---- Code call-out 4.4: Synthetic control, difference-in-differences, and synthetic difference-in-differences
sdid cigsale statename year treated, method(sc) vce(placebo) ///
graph g1on g1_opt(ylabel(-110(20)50) xtitle("")) ///
g2_opt(ylabel(0(25)150) ytitle("Packs per capita"))

* ---- Code call-out 4.4: Synthetic control, difference-in-differences, and synthetic difference-in-differences
sdid cigsale statename year treated, method(did) vce(placebo) ///
graph g1on g1_opt(ylabel(-110(20)50) xtitle("")) ///
g2_opt(ylabel(0(25)150) ytitle("Packs per capita"))
