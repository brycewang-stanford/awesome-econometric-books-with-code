* ---- Illustrating Diff-in-Diff with a Regression
* equivalence.do.  Showing that a particular OLS specification is numerically equivalent to "four averages and three subtractions". Data from Cheng and Hoekstra (2013) castle doctrine study. 

clear 
capture log close

use https://github.com/scunning1975/mixtape/raw/master/castle.dta, clear
xtset sid year

* Keep only states treated in 2006 and those never treated
drop if effyear==2005 | effyear==2007 | effyear==2008 | effyear==2009

* Create dummies for treatment states and post treatment period
drop    post
gen     post = 0
replace post = 1 if year>=2006

gen     treat = 0
replace treat = 1 if effyear==2006

* Four averages
egen y11 = mean(l_homicide) if post==1 & treat==1
egen y10 = mean(l_homicide) if post==0 & treat==1
egen ey11 = max(y11)
egen ey10 = max(y10)

egen y01 = mean(l_homicide) if post==1 & treat==0
egen y00 = mean(l_homicide) if post==0 & treat==0
egen ey01 = max(y01)
egen ey00 = max(y00)

* Diff-in-diff equation as "four averages and three subtractions"
gen did = (ey11 - ey10) - (ey01 - ey00) // (1.798907 - 1.78607 ) - (1.196448 - 1.251846)
sum did // 0.0682359
di (1.798907 - 1.78607 ) - (1.196448 - 1.251846) // 0.068235

* OLS regression model equivalence
xi: reg l_homicide post treat i.post*i.treat, cluster(state) // 0.0682359

* ---- Illustrating Diff-in-Diff with a Regression
* name: equivalence.do
* author: scott cunningham
* description: OLS and Manual are the same

clear 
capture log close

use https://github.com/scunning1975/mixtape/raw/master/castle.dta, clear
xtset sid year

drop if effyear==2005 | effyear==2007 | effyear==2008 | effyear==2009

drop    post
gen     post = 0
replace post = 1 if year>=2006

gen     treat = 0
replace treat = 1 if effyear==2006

keep if year==2006 | year==2005

* Example 1: OLS regression with interactions
reg l_homicide post##treat, cluster(sid)

* Example 2: Twoway fixed effects (state and year fixed effects)
xtreg l_homicide c.treat#c.post i.year, fe vce(cluster sid)

* Example 3: Regress "long difference" onto treatment dummy
preserve
    keep sid year l_homicide prison treat
    reshape wide l_homicide prison, i(sid) j(year)
    gen diff = l_homicide2006 - l_homicide2005
    reg diff treat, vce(cluster sid)
restore

* ---- No Anticipation Assumption
* name: na.do

clear
capture log close
set seed 20200403

* First create the states
set obs 40
gen state = _n

* Finally generate 1000 firms.  These are in each state. So 25 per state.
expand 25
bysort state: gen firms=runiform(0,5)
label variable firms "Unique firm fixed effect per state"

* Second create the years
expand 4
sort state
bysort state firms: gen year = _n
gen n=year

replace year = 1990 if year==1
replace year = 1991 if year==2
replace year = 1992 if year==3
replace year = 1993 if year==4
egen id =group(state firms)

* Treatment group is upper half
gen     group=0
replace group=1 if id >= 500

* Correct start date so that NA is satisfied
gen     post=0  
replace post=1 if year >= 1991

* Incorrect start date so that NA is violated
gen     post_na=0
replace post_na=1 if year>=1992

* Data generating process
gen e   = rnormal(0,1)

* Potential outcomes
gen     y0 = firms + n + e 

* Constant treatment effects
gen     y1_c = y0
replace y1_c = y0 + 10 if year>=1991

* dynamic treatment effects
gen     y1_d = y0 
replace y1_d = y0 + 10 if year==1991
replace y1_d = y0 + 20 if year==1992
replace y1_d = y0 + 30 if year==1993

* Treatment effects
gen     delta_c = y1_c - y0
gen     delta_d = y1_d - y0

su delta_c if year>=1991 & group==1
su delta_d if year>=1991 & group==1

* Treatment period
gen     d = 0
replace d = 1 if year>=1991 & group==1

* Switching equation for constant
gen     y_c = d*y1_c + (1-d)*y0
gen     y_d = d*y1_d + (1-d)*y0

* Aggregate causal parameters
egen att_c = mean(delta_c) if year>=1991 & group==1

egen att_d = mean(delta_d) if year>=1991 & group==1

su att_c att_d

* Correct specification
regress y_c group##post, robust // did = 10
regress y_d group##post, robust // did = 20

* Incorrect specification
regress y_c group##post_na if year>=1991, robust // did = 0
regress y_d group##post_na if year>=1991, robust // did = 15
