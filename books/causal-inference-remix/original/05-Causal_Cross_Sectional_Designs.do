* ---- Titanic Example
* Simple difference in mean outcome and checks for covariate balance

use https://github.com/scunning1975/mixtape/raw/master/titanic.dta, clear
numlabel, add

gen female=(sex==0)
label variable female "Female"
gen male=(sex==1)
label variable male "Male"

gen     s=1 if (female==1 & age==1) // adult female
replace s=2 if (female==1 & age==0) // child female
replace s=3 if (female==0 & age==1) // adult male
replace s=4 if (female==0 & age==0) // child male

gen     d=1 if class==1
replace d=0 if class!=1

summarize survived if d==1 // 0.6246154, or 62.5 percent of first class survived
gen ey1=r(mean)
summarize survived if d==0 // 0.2707889, or 27.1 percent of other classes survived
gen ey0=r(mean)

gen sdo=ey1-ey0
su sdo // 0.3538265, or 35.4 percentage point higher survival if seated in first class versus any other class.

regress survived d // 0.3538265, the same number as before.

* Check for imbalance in women (female=1) and children (age=1)
bysort d: summarize age
bysort d: summarize female

* Check for imbalance by strata
tab s, gen(s)
bysort d: summarize s1-s4

exit

* ---- Titanic Example
* Subclassification estimates of the average causal effect of first class on surviving the Titanic sinking
clear
capture log close
use https://github.com/scunning1975/mixtape/raw/master/titanic.dta, clear

* Step 1: Stratify the data by sex and age
gen     adult_male = 0
replace adult_male = 1 if sex==1 & age==1

gen     adult_female = 0
replace adult_female = 1 if sex==0 & age==1

gen     child_male = 0
replace child_male = 1 if sex==1 & age==0

gen     child_female = 0
replace child_female = 1 if sex==0 & age==0

gen     first_class = 0
replace first_class = 1 if class==1

* Step 2: Calculate differences in mean survival rate for all four strata
su survived if adult_female==1 & first_class==1
gen ey11=r(mean)
label variable ey11 "Average survival for adult females in first class"
su survived if adult_female==1 & first_class==0
gen ey10=r(mean)
label variable ey10 "Average survival for adult females in other class cabins"
gen diff_af=ey11-ey10
label variable diff_af "Simple difference in survival rates for adult females"

su survived if adult_male==1 & first_class==1
gen ey21=r(mean)
label variable ey21 "Average survival rate for adult males in first class"
su survived if adult_male==1 & first_class==0
gen ey20=r(mean)
label variable ey20 "Average survival rate for adult males in other class cabins"
gen diff_am=ey21-ey20
label variable diff_am "Difference in survival rates for male adults"

su survived if child_male==1 & first_class==1
gen ey31=r(mean)
label variable ey31 "Average survival rate for male children in first class"
su survived if child_male==1 & first_class==0
gen ey30=r(mean)
label variable ey30 "Average survival rate for male children in other class cabins"
gen diff_cm=ey31-ey30 
label variable diff_cm "Difference in survival rates for male children"

su survived if child_female==1 & first_class==1
gen ey41=r(mean)
label variable ey41 "Average survival rate for female children in first class"
su survived if child_female==1 & first_class==0
gen ey40=r(mean)
label variable ey40 "Average survival rate for female children in other class cabins"
gen diff_cf=ey41-ey40
label variable diff_cf "Difference in survival rates for female children"

* Calculate weights for each causal parameter: ATE, ATT and ATU

* Step 3: Display the number of observations. Compare this with the chapter
bysort first_class: tab sex age, freq
bysort first_class: su survived if adult_male==1
bysort first_class: su survived if adult_female==1
bysort first_class: su survived if child_male==1
bysort first_class: su survived if child_female==1


* Step 3 (cont): Now construct the weights based on the counts for each parameter

* Strata counts for ATE
count if adult_female==1 // Counts of adult females
gen ate_af = `r(N)'
count if adult_male==1 // Counts of adult males
gen ate_am = `r(N)'
count if child_male==1  // Counts of male children 
gen ate_cm = `r(N)'
count if child_female==1 // Counts of female children
gen ate_cf = `r(N)'

count
gen ate_N = `r(N)'

* Construct weights for ATE by strata
gen     wt_ate_af = ate_af/ate_N
gen     wt_ate_am = ate_am/ate_N
gen     wt_ate_cm = ate_cm/ate_N
gen     wt_ate_cf = ate_cf/ate_N

su *ate* // Double check your work

* Strata counts for first class for ATT
count if adult_female==1 & first_class==1 // Counts of adult females in first class
gen att_af1 = `r(N)'
count if adult_male==1 & first_class==1 // Counts of adult males in first class
gen att_am1 = `r(N)'
count if child_male==1 & first_class==1 // Counts of male children  in first class
gen att_cm1 = `r(N)'
count if child_female==1 & first_class==1 // Counts of female children in first class
gen att_cf1 = `r(N)'

count if first_class==1
gen att_N = `r(N)'

* Construct weights for ATT by strata
gen     wt_att_af = att_af/att_N
gen     wt_att_am = att_am/att_N
gen     wt_att_cm = att_cm/att_N
gen     wt_att_cf = att_cf/att_N

su *att* // Double check your work

* Strata counts for non-first class for ATU
count if adult_female==1 & first_class==0 // Counts of adult females in other classes
gen atu_af0 = `r(N)'
count if adult_male==1 & first_class==0 // Counts of adult males in other classes
gen atu_am0 = `r(N)'
count if child_male==1 & first_class==0 // Counts of male children in other classes 
gen atu_cm0 = `r(N)'
count if child_female==1 & first_class==0 // Counts of female children in other classes
gen atu_cf0 = `r(N)'

count if first_class==0
gen atu_N = `r(N)'

* Construct weights for ATU by strata
gen     wt_atu_af = atu_af/atu_N
gen     wt_atu_am = atu_am/atu_N
gen     wt_atu_cm = atu_cm/atu_N
gen     wt_atu_cf = atu_cf/atu_N

su *atu* // Double check your work

* Step 4: Estimate aggregate parameters using corresponding weights and differences within strata

gen ate_strat = .
gen att_strat = .
gen atu_strat = .

replace ate_strat = (wt_ate_af * diff_af) + (wt_ate_am * diff_am) + (wt_ate_cm * diff_cm) + (wt_ate_cf * diff_cf)
label variable ate_strat "Stratification weighted estimate of ATE"

replace att_strat = (wt_att_af * diff_af) + (wt_att_am * diff_am) + (wt_att_cm * diff_cm) + (wt_att_cf * diff_cf)
label variable att_strat "Stratification weighted estimate of ATT"

replace atu_strat = (wt_atu_af * diff_af) + (wt_atu_am * diff_am) + (wt_atu_cm * diff_cm) + (wt_atu_cf * diff_cf)
label variable atu_strat "Stratification weighted estimate of ATU"

sum *_strat // Double check your work

* ---- Nearest Neighbors in Multiple Dimensions and Minimized Distance
* nearest neighbor match with two confounders

use "https://github.com/scunning1975/mixtape/raw/master/nnmatch_distance.dta", clear

* Estimate ATT using nearest neighbor match
teffects nnmatch (earnings age gpa) (treat), atet gen(osample) metric(euclidean) // ATT = 1607.50

* Step 1: Create a variable for matched outcomes
gen matched_outcome = .
gen distance = .

* Step 2: Fill matched_outcome and calculate Euclidean distances
foreach i in 1/30 {  // Iterate over all units
    if treat == 1 {
        * Find the matched control unit using osample1
        replace matched_outcome = earnings[osample1[_n]] if treat == 1
    }
}

gen diff_in_means = earnings - matched_outcome

* Step 3: Display results to verify
list unitid age gpa earnings diff_in_means treat osample1 matched_outcome  if treat == 1

su diff_in_means // ATT = 1607.50

* Estimate ATT using nearest neighbor match with Mahanalobis distance
teffects nnmatch (earnings age gpa) (treat), atet metric(maha)

* ---- Bias-Correction Steps Using Outcome Regression Imputation
* nnmatch1.do. Estimates ATT using nearest neighbor matching both manually and with nnmatch.

* Part 1. Load in the simulated data.
clear

* Manually input the data
input str5 person str5 y1 str5 y0 d age
"Andy"  "200"    "."     1 23
"Betty" "250"    "."     1 27
"Chad"  "150"    "."     1 29
"Doug"  "300"    "."     1 22
"Edith" "."      "225"   0 27
"Fred"  "."      "500"   0 32
"Gina"  "."      "200"   0 26
"Hank"  "."      "190"   0 26
"Inez"  "."      "180"   0 28
"Janet" "."      "140"   0 29
end

* Display the data
list

destring y1 y0 d age, force replace

* Number them
gen unit=_n

* Switching equation
gen earnings = d*y1 if d==1
replace earnings = (1-d)*y0 if d==0

* Display the table in Stata's browser
list, noobs sep(0)

* Just check I'm doing this all correct by first manually estimating the ATT without bias adjustment.

teffects nnmatch (earnings age) (d), nn(1) atet gen(match1) // get matches

* Initialize y0_match
gen y0_match = .

* Loop over each observation to assign y0_match for treatment group based on match11 and match12
forvalues i = 1/`=_N' {
    * If the observation is a treated unit
    if d[`i'] == 1 {
        * Get the match ids
        local match_id1 = match11[`i']
        local match_id2 = match12[`i']
        
        * Check if match12 is missing
        if !missing(`match_id2') {
            * Assign y0_match as the average of y0 of the matched control units
            replace y0_match = (y0[`match_id1'] + y0[`match_id2']) / 2 if _n == `i'
        }
        else {
            * Assign y0_match based on y0 of the single matched control unit
            replace y0_match = y0[`match_id1'] if _n == `i'
        }
    }
}

* Display the data
list

* Estimate individual treatment effects
gen te = y1 - y0_match if d==1

* Perform nearest neighbor matching and generate output variables
teffects nnmatch (earnings age) (d), nn(1) atet generate(nn_)

* Predict treatment effects and potential outcomes
predict te_nnmatch, te
predict y0_nnmatch, po

* Display results
list unit person y1 y0 d age earnings match11 match12 y0_match nn_1 nn_2 te_nnmatch y0_nnmatch if d==1
su te // Estimated ATT is 36.25 same as nnmatch package

* ---- Frisch-Waugh-Lovell Theorem
* fwl.do

clear
capture log close
set seed 1500
set obs 4000

* generate data
gen age = rnormal(25,2)
gen gpa = runiform(1,4)

sum gpa
replace gpa=gpa-r(mean)

gen y0 = 15000 + 0.5*age + 1.5*gpa + rnormal(1000,250)
gen y1 = y0 + 1500 

gen delta = y1-y0 // ATE = 1500

gen d = 0
replace d = 1 in 1/1500

gen earnings = d * y1 + (1-d) * y0

* step 1: auxilary regression
reg d age gpa
predict dhat

* step 2: residualize dhat
gen dtilde = d-dhat

* step 3: regression

reg earnings dtilde
reg earnings age gpa d

* ---- Practical Guide to Unconfoundedness: NSW Data Exercise
* dw_ipw.do
capture log close
clear

* Reload experimental group data
use https://github.com/scunning1975/mixtape/raw/master/nsw_mixtape.dta, clear
reg re78 treat // $1,794.34
reg re75 treat // Checking baseline differences

* Now merge in the CPS controls from footnote 2 of Table 2 (Dehejia and Wahba 2002)
drop if treat==0
append using https://github.com/scunning1975/mixtape/raw/master/cps_mixtape.dta

* Dehejia and Wahba (2002) propensity score specification
gen agesq=age*age
gen agecube=age*age*age
gen edusq=educ*edu
gen u74 = 0 if re74!=.
replace u74 = 1 if re74==0
gen u75 = 0 if re75!=.
replace u75 = 1 if re75==0
gen interaction1 = educ*re74
gen re74sq=re74^2
gen re75sq=re75^2
gen interaction2 = u74*hisp

* Step 2. Sample Means and Standard Deviations
summarize age  educ  marr nodegree black hisp re74 re75 u74 u75  if treat==1
summarize age  educ  marr nodegree black hisp re74 re75 u74 u75  if treat==0

* Step 3: Estimate and plot propensity score 
logit treat age agesq agecube educ edusq marr nodegree black hisp re74 re75 u74 u75 interaction1 
predict pscore
label variable pscore "Propensity Score"

* Now look at the propensity score distribution for treatment and control groups
twoway (histogram pscore if treat==1, color(green) lcolor(black)) ///
       (histogram pscore if treat==0, fcolor(none) lcolor(black)), ///
       legend(order(1 "NSW Sample" 2 "CPS Sample") size(small)) ///
       title("Distribution of Propensity Score") ///
       note("Male NSW Participants using DW sub-sample.") ///
       xtitle("Propensity Score")
       
* Step 4. Trim (Crump, et al. 2009)
preserve
drop if pscore<0.1
drop if pscore>0.9

* Step 5. Estimation of target parameter (e.g., ATT)

*-> 5(i). Inverse probability weighting 
gen ipw = treat + (1-treat) * pscore/(1-pscore)

reg re78 i.treat [aw=ipw], robust

*-> 5(ii). Propensity Score Matching
teffects psmatch (re78) (treat age agesq agecube educ edusq marr nodegree black hisp re74 re75 u74 u75, logit), atet gen(ps_cps) nn(1)

*-> 5(iii). Abadie and Imbens nearest neighbor matching without and with bias adjustment
teffects nnmatch (re78 age agesq agecube educ edusq marr nodegree black hisp re74 re75 u74 u75) (treat), atet nn(1) metric(maha) 
  
teffects nnmatch (re78 age agesq agecube educ edusq marr nodegree black hisp re74 re75 u74 u75) (treat), atet nn(1) metric(maha) biasadj(age agesq agecube educ edusq marr nodegree black hisp re74 re75 u74 u75)

*-> 5(iv). Regression adjustment
teffects ra (re78 age agesq agecube educ edusq marr nodegree black hisp re74 re75 u74 u75) (treat), atet

* Step 6. Falsifications
restore
logit treat age agesq agecube educ edusq marr nodegree black hisp re74 u74 interaction1 
predict new_pscore
label variable new_pscore "Falsification Propensity Score"

*-> Trim
drop if new_pscore<0.1
drop if new_pscore>0.9

*-> 6(i). Inverse probability weighting 
gen new_ipw = treat + (1-treat) * new_pscore/(1-new_pscore)

reg re75 i.treat [aw=new_ipw], robust

*-> 6(ii). Propensity Score Matching
teffects psmatch (re75) (treat age agesq agecube educ edusq marr nodegree black hisp re74 u74, logit), atet gen(ps_cps3) nn(1)

*-> 6(iii). Abadie and Imbens nearest neighbor matching without and with bias adjustment
teffects nnmatch (re75 age agesq agecube educ edusq marr nodegree black hisp re74 u74) (treat), atet nn(1) metric(maha) 
  
teffects nnmatch (re75 age agesq agecube educ edusq marr nodegree black hisp re74 u74) (treat), atet nn(1) metric(maha) biasadj(age agesq agecube educ edusq marr nodegree black hisp re74 u74)

*-> 6(iv). Regression adjustment
teffects ra (re75 age agesq agecube educ edusq marr nodegree black hisp re74 u74) (treat), atet
