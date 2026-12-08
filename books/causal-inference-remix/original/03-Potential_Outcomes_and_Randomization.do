* ---- Decomposing a Correlation into Causal Effects and Bias
*****************************************************
 * name: perfect_doctor.do
 * author: scott cunningham (baylor)
 * description: simulation of a perfect doctor assigning the treatment
 * last update: december 21, 2022
 *****************************************************
 clear
 capture log close
 set seed 20200403
 
 * 100 people with differing levels of covid symptoms
 
 set obs 100000
 gen person = _n
 
 * Potential outcomes (Y0): life-span if no vent
 gen     y0 = rnormal(9.4,4)
 replace y0=0 if y0<0
 
 * Potential outcomes (Y1): life-span if  assigned to vents
 gen     y1 = rnormal(10,4)
 replace y1=0 if y1<0
 
 * Defined individual treatment effect
 gen delta = y1-y0
 su delta // ATE is 0.59
 
 * Perfect doctor assigns vents only to those who need it
 gen        vents=0
 replace    vents=1 if delta>0
 label variable vents "Perfect Doctor Assigns vents"
 
 * Aggregate Causal Parameters
 egen ate0 = mean(delta)                // 0.59
 egen att0 = mean(delta) if vents==1    // 4.73
 egen atu0 = mean(delta) if vents==0    // -4.32
 egen ate=max(ate0)
 egen att=max(att0)
 egen atu=max(atu0)
 
 * Switching equation is Y = DY1 + (1-D)Y0 which gives us realized outcomes
 gen y=vents*y1 + (1-vents)*y0
 
 * Calculate EY0 for vent group and no vent group so we can calculate selection bias
 egen ey0_y1        = mean(y0) if vents==1 // 7.35
 egen ey0_y0        = mean(y0) if vents==0 // 11.97
 egen ey01          = max(ey0_y1)
 egen ey00          = max(ey0_y0)
 gen selection_bias = ey01 - ey00           // -4.49
 
 * Share of units treated with vents
 egen pi = mean(vents) // 0.54215
 
 * Two equivalent ways to calculate a simple difference in means: OLS and SDO
 reg y vents, robust // 0.24 vs. ate of 0.24
 bysort vents: su y
  
gen sdo = ate + selection_bias + (1-pi)*(att-atu)
di .5877381 + -4.486844 + (1-.54215 )*(4.72941 - -4.316504)
su

* ---- Decomposing a Correlation into Causal Effects and Bias
*****************************************************
 * name: bad_doctor.do
 * author: scott cunningham (baylor)
 * description: simulation of a bad doctor assigning the treatment
 * last update: december 21, 2022
 *****************************************************
 clear
 capture log close
 set seed 20200403
 
 * 100,000 people with differing levels of covid symptoms
 
 set obs 100000
 gen person = _n
 
 * Potential outcomes (Y0): life-span if no vent
 gen     y0 = rnormal(9.4,4)
 replace y0=0 if y0<0
 
 * Potential outcomes (Y1): life-span if  assigned to vents
 gen     y1 = rnormal(10,4)
 replace y1=0 if y1<0
 
 * Defined individual treatment effect
 gen delta = y1-y0
 su delta // ATE is 0.59
 
 * Bad doctor assignment puts you on vents if you're the first 50000 people
 gen        vents=0
 replace    vents=1 in 1/50000
 label variable vents "Bad Doctor Assigns vents"
 
 * Aggregate Causal Parameters
 egen ate0 = mean(delta)                // 0.59
 egen att0 = mean(delta) if vents==1    // 0.59
 egen atu0 = mean(delta) if vents==0    // 0.59
 egen ate=max(ate0)
 egen att=max(att0)
 egen atu=max(atu0)
 
 * Switching equation is Y = DY1 + (1-D)Y0 which gives us realized outcomes
 gen y=vents*y1 + (1-vents)*y0
 
 * Calculate EY0 for vents group and no vents group so we can calculate selection bias
 egen ey0_y1        = mean(y0) if vents==1 // 9.394
 egen ey0_y0        = mean(y0) if vents==0 // 9.412
 egen ey01          = max(ey0_y1)
 egen ey00          = max(ey0_y0)
 gen selection_bias = ey01 - ey00 // -0.02
 
 * Share of units treated with vents
 egen pi = mean(vents) // 0.5
 
 * Two equivalent ways to calculate a simple difference in means: OLS and SDO
 reg y vents, robust // 0.56 vs. ate of 0.56
 bysort vents: su y
  
 gen sdo = ate + selection_bias + (1-pi)*(att-atu)
 display 0.5877381 + -.0234346 + (1-.5)*(0.585681 - 0.5897952)
 su

* ---- Jensen and Miller (2008): “Giffen Behavior and Subsistence Consumption”
***************************************************************************
* name: giffen.do
* author: robert jensen and nolan miller (changes made by scott cunningham)
* description: replicating tables and regressions from their aer on giffen behavior
* last updated: december 22, 2022
***************************************************************************

/*.do file to replicate parts of table 3 from "Giffen Behavior and Subsistence Consumption," by Robert Jensen and Nolan Miller. See readme.pdf for data description.*/

clear
capture log close
use https://github.com/scunning1975/mixtape/raw/master/Giffen.dta, clear

* Jensen and Miller 2008, portions of Table 3, Hunan regression, rice.

* Column 1: Full sample
areg pct_ch_hh_rice pct_ch_sub_rice_arc pct_ch_hh_pay pct_ch_hh_nonwage pct_ch_hh_people if province=="Hunan" & person_id==min_p, absorb(county_time) cluster(hhid)

* Column 2: Calorie share less than or equal to 0.8     
areg pct_ch_hh_rice pct_ch_sub_rice_arc pct_ch_hh_pay pct_ch_hh_nonwage pct_ch_hh_people  if province=="Hunan"&person_id==min_p & hh_staple_calorie_share_1<=.8, absorb(county_time) cluster(hhid)

* Column 3: Calorie share more than 0.8     
areg pct_ch_hh_rice pct_ch_sub_rice_arc pct_ch_hh_pay pct_ch_hh_nonwage pct_ch_hh_people  if province=="Hunan"&person_id==min_p & hh_staple_calorie_share_1>.8, absorb(county_time) cluster(hhid)

* Column 4: Calorie share between 0.6 and 0.8       
areg pct_ch_hh_rice pct_ch_sub_rice_arc pct_ch_hh_pay pct_ch_hh_nonwage pct_ch_hh_people  if province=="Hunan"&person_id==min_p & hh_staple_calorie_share_1>=.6 & hh_staple_calorie_share_1<=.8, absorb(county_time) cluster(hhid)

capture log close
exit

* ---- Step 6: Calculate the Exact \(p\)-Value
use https://github.com/scunning1975/mixtape/raw/master/ri.dta, clear

tempfile ri
gen id = _n
save "`ri'", replace

* Create combinations
* ssc install percom
combin id, k(4)
gen permutation = _n
tempfile combo
save "`combo'", replace

forvalue i =1/4 {
    ren id_`i' treated`i'
}


destring treated*, replace
cross using `ri'
sort permutation name
replace d = 1 if id == treated1 | id == treated2 | id == treated3 | id == treated4
replace d = 0 if ~(id == treated1 | id == treated2 | id == treated3 | id == treated4)

* Calculate true effect using absolute value of SDO
egen    te1 = mean(y) if d==1, by(permutation)
egen    te0 = mean(y) if d==0, by(permutation)

collapse (mean) te1 te0, by(permutation)
gen     ate = te1 - te0
keep    ate permutation

sort ate
gen rank = _n
su rank if permutation==1
gen pvalue = (`r(mean)'/70)
list pvalue if permutation==1
* pvalue equals 0.6

* ---- Revisiting Step 2 with Different Test Statistics
clear
input  d y
0    0.22         
0   -0.87        
0   -2.39        
0   -1.79        
0    0.37         
0   -1.54        
0    1.28         
0   -0.31        
0   -0.74        
0    1.72         
0    0.38         
0   -0.17        
0   -0.62        
0   -1.10        
0    0.30         
0    0.15         
0    2.30         
0    0.19         
0   -0.50        
0   -0.09        
1   -5.13 
1   -2.19 
1   -2.43 
1   -3.83 
1    0.50 
1   -3.25 
1    4.32 
1    1.63 
1    5.18 
1   -0.43 
1    7.11 
1    4.87 
1   -3.10 
1   -5.81 
1    3.76 
1    6.31 
1    2.58 
1    0.07 
1    5.76 
1    3.50
end

// Generate ranks for eCDF
sort d y
by d: gen eCDF = _n / _N

// Plot the eCDFs for each group
twoway (line eCDF y if d==1, lcolor(red) lwidth(medium) lpattern(solid) ) ///
       (line eCDF y if d==0, lcolor(blue) lwidth(medium) lpattern(dash) ), ///
       title(Kolmogorov-Smirnov Test: eCDF) ///
       legend(order(1 "Treatment" 2 "Control")) ytitle("eCDF") xtitle("y")

// Conduct the Kolmogorov-Smirnov test
ksmirnov y, by(d) exact

* ---- Revisiting Step 5: Approximate \(p\)-Values
use https://github.com/scunning1975/mixtape/raw/master/thornton_hiv.dta, clear

tempfile hiv
save "`hiv'", replace

* Calculate true effect using absolute value of SDO
* Step 2 (step 1 was Fisher sharp null) is the test statistic. 
* I use the SDO.

egen    te1 = mean(got) if any==1
egen    te0 = mean(got) if any==0

collapse (mean) te1 te0
gen     ate = te1 - te0
keep    ate
gen iteration = 1

tempfile permute1
save "`permute1'", replace

* Create a 999 datasets - step 3, randomized treatment vector.

forvalues i = 2/1000 {

use "`hiv'", replace

drop any // drop the treatment assignemt
set seed `i'
gen random_`i' = runiform()
sort random_`i'
gen one=_n
drop random*
sort one

gen     any = 0 // create a new one based on randomization
replace any = 1 in 1/2222

* Calculate test statistic using absolute value of SDO
egen    te1 = mean(got) if any==1
egen    te0 = mean(got) if any==0

collapse (mean) te1 te0
gen     ate = te1 - te0
keep    ate

gen     iteration = `i'
tempfile permute`i'
save "`permute`i''", replace

}

use "`permute1'", replace
forvalues i = 2/1000 {
    append using "`permute`i''"
}

tempfile final
save "`final'", replace

* Calculate exact p-value
gsort -ate
gen rank = _n
su rank if iteration==1
gen pvalue = (`r(mean)'/1000)
list if iteration==1
