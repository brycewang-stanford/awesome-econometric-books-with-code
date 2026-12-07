*------------------------------------------------------------------------------------------*

* Disclaimer: The following code is provided as is and should be used at your own risk.    *
* No user support is available                                                             *

* Teresa Bago d'Uva, February 2012                                                         *


* This program relates to the material described in Chapter 4 of the book 
* Jones, A.M., Rice, N., Bago d'Uva, T. & Balia, S. (2012)
* "Applied Health Economics", London: Routledge {ISBN: 9780415397728}  

* To run this do-file (main file) in Stata the user must:
* 1) Install the user-written command esttab using "net sj 7-2 st0085_1" followed by       * 
*    "net install st0085_1"
* 2) Store the ancillary do-files "gop do file.do" and "hopit do file.do" in the same      *
*    directory as the main file                                                            *   


*------------------------------------------------------------------------------------------*
* SECTION 4.2: DATA PREPARATION                                                            *
*------------------------------------------------------------------------------------------*

clear all

* Merge the files of modules that will be used in this case study:  i) cover screen,       *
* ii) generated variables on educational achievement and iii) vignettes and own health     *
use  "AHE_2ed_Ch_4a.dta", clear
merge mergeid using "AHE_2ed_Ch_4b.dta" "AHE_2ed_Ch_4c.dta"

* Keep only variables which will be used in this case study                                *
keep mergeid _merge2 gender v5 v20 v22 v24 country isced_r  int_year  yrbirth

* Consider only French data and disregard individuals who do not appear in vignettes file  *
keep if _merge2*(country==17)
drop _merge2 country

*** Prepare data on own self-reported health and vignettes in the domain of breathing,   ***
*** from vignettes questionnaire                                                         ***
ren v5 y
ren v20 vig1
ren v22 vig2
ren v24 vig3
label variable vig1 "Breathing vignette 1"
label variable vig2 "Breathing vignette 2"
label variable vig3 "Breathing vignette 3"

* Recode vignettes and own health to be increasing in good health						   *
label define labels_health 5 "none" 4 "mild" 3 "moderate" 2 "severe" 1 "extreme" 
foreach var in y vig1 vig2 vig3 {
replace `var' = 6-`var' 
label values `var' labels_health  
}


*** Prepare covariates                                                                   ***

* Education: categorical variable and respective dummies								   *
gen isced01 =(isced_r==0)+(isced_r==1) if (isced_r!=.)*(isced_r<90)
gen isced2 =(isced_r==2) if (isced_r!=.)*(isced_r<90)
gen isced34 =(isced_r==3)+(isced_r==4) if (isced_r!=.)*(isced_r<90)
gen isced56 =(isced_r==5)+(isced_r==6) if (isced_r!=.)*(isced_r<90)
drop isced_r

gen isced_categ = isced01*1 + isced2*2 + isced34*3 + isced56*4
label define labels_isced 1 "isced 01" 2 "isced 2" 3 "isced 34" 4 "isced 56" 
label values isced_categ labels_isced
tab isced_c

* Age 																					   *
gen age = int_year - yrbirth if (int_year!=.)*(yrbirth!=.)*(yrbirth>0)
drop  int_year yrbirth

* Gender 																			       *
gen female = gender -1
drop gender

*** Drop observations with missings:													 ***
* - in all vignette ratings:															   *
drop if (vig1==.)&(vig2==.)&(vig3==.)
* - at least one explanatory variable or own health:                                       *
drop if (y==.)|(age==.)|(female==.)|(isced2==.)|(isced34==.)|(isced56==.)

*** Generate list of covariates                                                          ***
global xvars female age isced2 isced34 isced56 




/*       THE DATASET NOW CONTAINS DATA FOR FRANCE FROM WAVE 1 OF SHARE    
mergeid- individual identifier
age - age in years
female - dummy variable
isced2, isced34, isced56: dummy variables for educational achievement 
isced_categ: categorical variable for educational achievement (01, 2, 34, 56)

y - self-assessed individual health in the domain of breathing
vig1-vig3 - ratings of 3 vignettes in the domain of breathing                             */



*------------------------------------------------------------------------------------------*
* SECTION 4.3: STANDARD ANALYSIS ASSUMING REPORTING HOMOGENEITY                            *
*------------------------------------------------------------------------------------------*

*** Estimate model and save results	                                                     ***
oprobit y $xvars
estimates store OPROBIT

*** Partial effects of covariates on probability of reporting best health category        ***
*** for reference individual (male, aged 64, isced01) according to ordered probit         ***
nlcom (PE_5_female: normal(_b[/cut4]-_b[age]*64) - normal(_b[/cut4]-_b[age]*64-_b[female]) )  ///
      (PE_5_age:    normal(_b[/cut4]-_b[age]*64) - normal(_b[/cut4]-_b[age]*65)            )  /// 
      (PE_5_isced2: normal(_b[/cut4]-_b[age]*64) - normal(_b[/cut4]-_b[age]*64-_b[isced2]) )  ///
      (PE_5_isced34:normal(_b[/cut4]-_b[age]*64) - normal(_b[/cut4]-_b[age]*64-_b[isced34]))  ///
      (PE_5_isced56:normal(_b[/cut4]-_b[age]*64) - normal(_b[/cut4]-_b[age]*64-_b[isced56])), post

* save partial effects
estimates store PE_5_OPROBIT
	  
* Alternative using Stata command margins (not applicable to models to be estimated below) *
qui oprobit y i.female age i.isced_categ
margins, dydx(*) predict(outcome(5)) at(age=64 female=0 isced_categ=1)


*------------------------------------------------------------------------------------------*
* SECTION 4.4: USING VIGNETTES TO IDENTIFY AND ADJUST FOR REPORTING HETEROGENEITY          *
*------------------------------------------------------------------------------------------*

*** Preparation of data                                                                  *** 

* Tabulation of vignettes                                                                  *
tab1 vig*

* Convert file to long format                                                              * 
reshape long vig, i(mergeid) j(vignum) 

* Create vignette dummies                                                                  *
tab vignum, gen (vigdum)
drop vigdum1


*------------------------------------------------------------------------------------------*
* SUB-SECTION 4.4.1: REPORTING BEHAVIOUR - MODELLING VIGNETTE RATINGS                      *
*------------------------------------------------------------------------------------------*

/* Model for parallel cut-point shift - 1st step of 2-step estimation of health equation
  with parallel cut-point shift 														  */ 

  
*** Estimate ordered probit model for the vignettes 		                             ***
oprobit vig $xvars vigdum*


*** Compute individual cut-points with parallel shift                                    ***

* Set vignette dummies equal to zero to be able to use xb to predict cut-point shift       *
replace vigdum2=0
replace vigdum3=0

predict minuscutptshift, xb

* New variables containing individual cut-points with parallel shift 	                   *
gen mu1par=_b[/cut1]-minuscutptshift
gen mu2par=_b[/cut2]-minuscutptshift
gen mu3par=_b[/cut3]-minuscutptshift
gen mu4par=_b[/cut4]-minuscutptshift

* Save cut-point 4 (ie, threshold for no health problems in the chosen domain)             *
* for reference individual - male, age 64, isced01							               *
gen minuscutptshift_ref = _b[age]*64 
scalar ref_mu4par = _b[/cut4] - minuscutptshift_ref 

* Restore vignette dummies                                                                 *
drop vigdum*
tab vignum, gen (vigdum)
drop vigdum1


/* Generalized ordered probit (GOP) model for non-parallel cut-point shift - 1st step of 
   2-step estimation of health equation with non-parallel cut-point shift        		  */ 


* Calls file where program for GOP is stored (this program is specific for the case
* of 3 vignettes and 5 response categories)
run "gop do file.do"

*** Estimate GOP for the vignettes                                                       ***
ml model lf gop (xb: vigdum*, nocons) (mu1: $xvars) (mu2: $xvars) (mu3: $xvars) (mu4: $xvars) if vig!=.
ml search
ml maximize



*** Tests of significance of variables in cut-points (Wald tests)                        ***

* Of all covariates in cut-points - test of reporting heterogeneity by all covariates      *
test ([mu1]) ([mu2]) ([mu3])  ([mu4]) 

* Of groups of variables in cut-points - test of heterogeneity by groups of covariates     *
test [mu1]female [mu2]female [mu3]female [mu4]female
test [mu1]age [mu2]age [mu3]age [mu4]age 
test [mu1]isced2 [mu2]isced2 [mu3]isced2 [mu4]isced2	 		    ///
	 [mu1]isced34 [mu2]isced34 [mu3]isced34  [mu4]isced34	    	///
	 [mu1]isced56 [mu2]isced56 [mu3]isced56  [mu4]isced56

	 
***			  Tests of parallel shift				                                     ***
test [mu1=mu2=mu3=mu4]
test [mu1]female=[mu2]female=[mu3]female=[mu4]female
test [mu1]age=[mu2]age=[mu3]age=[mu4]age
test ([mu1]isced2=[mu2]isced2=[mu3]isced2=[mu4]isced2)    		   ///
	 ([mu1]isced34=[mu2]isced34=[mu3]isced34=[mu4]isced34)  	   ///
	 ([mu1]isced56=[mu2]isced56=[mu3]isced56=[mu4]isced56)


*** Compute individual cut-points from estimates of gop for vignettes                    ***
predict mu1, eq(mu1)
predict mu2, eq(mu2)
predict mu3, eq(mu3)
predict mu4, eq(mu4)
         
* Save cut-point 4 (ie, threshold for no health problems in the chosen domain)             *
* for reference individual - male, age 64, isced01							               *
scalar ref_mu4 = _b[mu4:_cons] + _b[mu4:age]*64 


*------------------------------------------------------------------------------------------*
* SUB-SECTION 4.4.2: HEALTH EQUATION ADJUSTED FOR REPORTING HETEROGENEITY                  *
*------------------------------------------------------------------------------------------*

/* 2nd step of estimation of health equation adjusted for parallel cut-point shift         */

* From now onwards, we use the file in wide format, so here we reshape it accordingly
* Before reshaping, we need to drop variables that were created in 
* long format that vary within individual
drop vigdum*
reshape wide vig, i(mergeid) j(vignum) 

* Create limits of intervals for interval regression for adjustment of parallel shift      *
gen y1par = mu1par*(y==2) + mu2par*(y==3) + mu3par*(y==4) + mu4par*(y==5)  if (y>1)
gen y2par = mu1par*(y==1) + mu2par*(y==2) + mu3par*(y==3) + mu4par*(y==4)  if (y<5)

*** Estimate interval regression and save results for later                              ***
intreg y1par y2par $xvars
estimates store TwoS_par

*** Partial effects of covariates on probability of reporting best health category       ***
*** for reference individual (male, aged 64, isced01)	according to 2-step estimation   ***
*** of model with parallel cut-point shift  											 ***
nlcom  (PE_5_female:  normal((ref_mu4par  - _b[_cons] - _b[age]*64)/exp([lnsigma]_b[_cons])) - normal((ref_mu4par  - _b[_cons] - _b[age]*64 - _b[female] )/exp([lnsigma]_b[_cons]))   ) ///
       (PE_5_age:     normal((ref_mu4par  - _b[_cons] - _b[age]*64)/exp([lnsigma]_b[_cons])) - normal((ref_mu4par  - _b[_cons] - _b[age]*65              )/exp([lnsigma]_b[_cons]))   ) ///  
       (PE_5_isced2:  normal((ref_mu4par  - _b[_cons] - _b[age]*64)/exp([lnsigma]_b[_cons])) - normal((ref_mu4par  - _b[_cons] - _b[age]*64 - _b[isced2] )/exp([lnsigma]_b[_cons]))   ) ///
       (PE_5_isced34: normal((ref_mu4par  - _b[_cons] - _b[age]*64)/exp([lnsigma]_b[_cons])) - normal((ref_mu4par  - _b[_cons] - _b[age]*64 - _b[isced34])/exp([lnsigma]_b[_cons]))   ) ///
       (PE_5_isced56: normal((ref_mu4par  - _b[_cons] - _b[age]*64)/exp([lnsigma]_b[_cons])) - normal((ref_mu4par  - _b[_cons] - _b[age]*64 - _b[isced56])/exp([lnsigma]_b[_cons]))   ), post
* Save results for later
estimates store PE_5_2S_par 


/* 2nd step of estimation of health equation adjusted for cut-point shift
  (from GOP, ie, not imposing parallel shift)					  				           */

* Create limits of intervals for interval regression for adjustment of cut-point shift     *
gen y1 = mu1*(y==2) + mu2*(y==3) + mu3*(y==4) + mu4*(y==5) if (y>1)
gen y2 = mu1*(y==1) + mu2*(y==2) + mu3*(y==3) + mu4*(y==4) if (y<5)

*** Estimate interval regression and save results for later                              ***
intreg y1 y2 $xvars
estimates store TwoS

*** Partial effects of covariates on probability of reporting best health category       ***
*** for reference individual (male, aged 64, isced01)	according to 2-step estimation   ***
*** of model with cut-point shift  											             ***
nlcom  (PE_5_female:  normal((ref_mu4  - _b[_cons] - _b[age]*64)/exp([lnsigma]_b[_cons])) - normal((ref_mu4  - _b[_cons] - _b[age]*64 - _b[female] )/exp([lnsigma]_b[_cons]))   ) ///
       (PE_5_age:     normal((ref_mu4  - _b[_cons] - _b[age]*64)/exp([lnsigma]_b[_cons])) - normal((ref_mu4  - _b[_cons] - _b[age]*65              )/exp([lnsigma]_b[_cons]))   ) ///  
       (PE_5_isced2:  normal((ref_mu4  - _b[_cons] - _b[age]*64)/exp([lnsigma]_b[_cons])) - normal((ref_mu4  - _b[_cons] - _b[age]*64 - _b[isced2] )/exp([lnsigma]_b[_cons]))   ) ///
       (PE_5_isced34: normal((ref_mu4  - _b[_cons] - _b[age]*64)/exp([lnsigma]_b[_cons])) - normal((ref_mu4  - _b[_cons] - _b[age]*64 - _b[isced34])/exp([lnsigma]_b[_cons]))   ) ///
       (PE_5_isced56: normal((ref_mu4  - _b[_cons] - _b[age]*64)/exp([lnsigma]_b[_cons])) - normal((ref_mu4  - _b[_cons] - _b[age]*64 - _b[isced56])/exp([lnsigma]_b[_cons]))   ), post
* Save results for later
estimates store PE_5_2S 



*------------------------------------------------------------------------------------------*
* SUB-SECTION 4.4.3:   1-STEP ESTIMATION OF HOPIT MODEL ADJUSTING FOR CUT-POINT SHIFT      *
*------------------------------------------------------------------------------------------*

* Calls file where program for HOPIT is stored (this program is specific for the case      *
* of 3 vignettes and 5 response categories)                                                *
run "hopit do file.do"

*** Estimate HOPIT                                                                       ***
ml model lf hopit (xb: $xvars) (sig:) (vigdum2:) (vigdum3:) (mu1: $xvars) (mu2: $xvars) (mu3: $xvars) (mu4: $xvars)  
ml search
ml maximize
* Save results                                                                             *
estimates store OneS_HOPIT


*** Tests of significance of variables in cut-points (Wald tests)                        ***

* Of all covariates in cut-points - test of reporting heterogeneity by all covariates      *
test ([mu1]) ([mu2]) ([mu3]) ([mu4])

* Of groups of variables in cut-points - test of heterogeneity by groups of covariates     *
test [mu1]female [mu2]female [mu3]female  [mu4]female
test [mu1]age [mu2]age [mu3]age  [mu4]age 
test [mu1]isced2 [mu2]isced2 [mu3]isced2 [mu4]isced2	 		///
	 [mu1]isced34 [mu2]isced34 [mu3]isced34 [mu4]isced34 		///
	 [mu1]isced56 [mu2]isced56 [mu3]isced56  [mu4]isced56

	 
***			  Tests of parallel shift				***
test [mu1=mu2=mu3=mu4]
test [mu1]female=[mu2]female=[mu3]female=[mu4]female
test [mu1]age=[mu2]age=[mu3]age=[mu4]age
test ([mu1]isced2=[mu2]isced2=[mu3]isced2=[mu4]isced2)	   		///
	 ([mu1]isced34=[mu2]isced34=[mu3]isced34=[mu4]isced34) 		///
   	 ([mu1]isced56=[mu2]isced56=[mu3]isced56=[mu4]isced56)
	 
*** Partial effects of covariates on probability of reporting best health category        ***
*** for reference individual (male, aged 64, isced01)	according to 1-step estimation    ***
*** of HOPIT model with cut-point shift												      *** 
nlcom  (PE_5_female:  normal((_b[mu4:_cons] + _b[mu4:age]*64 - _b[xb:_cons] - _b[xb:age]*64)/_b[sig:_cons]) - normal((_b[mu4:_cons] + _b[mu4:age]*64 - _b[xb:_cons] - _b[xb:age]*64 - _b[xb:female] )/_b[sig:_cons])   ) ///
       (PE_5_age:     normal((_b[mu4:_cons] + _b[mu4:age]*64 - _b[xb:_cons] - _b[xb:age]*64)/_b[sig:_cons]) - normal((_b[mu4:_cons] + _b[mu4:age]*64 - _b[xb:_cons] - _b[xb:age]*65                 )/_b[sig:_cons])   ) ///  
       (PE_5_isced2:  normal((_b[mu4:_cons] + _b[mu4:age]*64 - _b[xb:_cons] - _b[xb:age]*64)/_b[sig:_cons]) - normal((_b[mu4:_cons] + _b[mu4:age]*64 - _b[xb:_cons] - _b[xb:age]*64 - _b[xb:isced2] )/_b[sig:_cons])   ) ///
       (PE_5_isced34: normal((_b[mu4:_cons] + _b[mu4:age]*64 - _b[xb:_cons] - _b[xb:age]*64)/_b[sig:_cons]) - normal((_b[mu4:_cons] + _b[mu4:age]*64 - _b[xb:_cons] - _b[xb:age]*64 - _b[xb:isced34])/_b[sig:_cons])   ) ///
       (PE_5_isced56: normal((_b[mu4:_cons] + _b[mu4:age]*64 - _b[xb:_cons] - _b[xb:age]*64)/_b[sig:_cons]) - normal((_b[mu4:_cons] + _b[mu4:age]*64 - _b[xb:_cons] - _b[xb:age]*64 - _b[xb:isced56])/_b[sig:_cons])   ), post

* Save partial effects                                                                     *
estimates store PE_5_HOPIT


*------------------------------------------------------------------------------------------*
* SUB-SECTION 4.4.4:  OVERVIEW                                                             *
*------------------------------------------------------------------------------------------*

* Create and display table with estimated coefficients 	  
esttab OPROBIT TwoS_par TwoS OneS_HOPIT, b(%10.4f) t(%10.4f) mtitles star(* 0.10 ** 0.05 *** 0.01) keep(main:)

* Create and display table with estimated partial effects 	  
esttab PE_5_OPROBIT PE_5_2S_par PE_5_2S  PE_5_HOPIT, b(%10.4f) t(%10.4f) mtitles star(* 0.10 ** 0.05 *** 0.01)





