version 12

* DISCLAIMER: The following code is provided as is and should be used at your own risk. 
* No user support is available.
*
* Silvia Balia, 2007, last updated 12 January 2012
*
* This program relates to the material described in Chapter 5 of the book 
* Jones, A.M., Rice, N., Bago d'Uva, T. & Balia, S. (2012)
* "Applied Health Economics. Second Edition", London: Routledge.  

*To run this do-file (main file) in Stata the user must:
*
*   1) store the ancillary do-files ("APE_mvprobit.do" and "APE_probit.do")  
*   in the same directory of the main file.  
*
*   2) install the user-written command mvprobit using "ssc install" 


* PRELIMINARIES

clear all
*set matsize 10000
*set maxvar 8000
set more off

* Alter the following command to match the folder that you are using:
cd "c:\My Documents\Routledge book\2nd edition\programs\"

capture log close
log using AHE_2ed_Ch_5.log, replace

use AHE_2ed_Ch_5.dta, clear


*----------------------------------------------------------------------------------------------------
/*Section 5.2: DATA AND SAMPLE*/

*FLAGGING STATUS 
tab flagcode

*DEFINE GLOBAL FOR VARIABLE LISTS
global xvars  "death sah nsmoker alqprud sc12 sc3 sc45 lhqdg lhqhndA lhqO lhqnone lhqoth married widow divorce seprd single full part unemp sick retd keephse wkshft1 wales north nwest yorks wmids emids anglia swest london scot rural suburb ethwheur  male height age age2 housown hou smother mothsmo fathsmo bothsmo alpa alma"

*DESCRIBE THE DATASET AND EXPLORE THE CHARACTERISTICS OF THE SURVEY SAMPLE*
describe $xvars
summ $xvars
tab death 

/*Section 5.3: DESCRIPTIVE ANALYSIS*/
*PARTIAL CORRELATIONS OF LIFESTYLES WITH SOCIOECONOMIC STATUS
global lifestyles "nsmoker alqprud"
foreach x of global lifestyles{
	pcorr `x' sc12 sc45
	}

foreach x of global lifestyles{
	pcorr `x'  lhqdg lhqhndA lhqoth lhqnone 
	}

*SAMPLE MEANS FOR GROUPS OF HEALTHY BEHAVIOURS*
gen ls1=nsmoker 
gen ls2=alqprud 
summ ls1-ls2
egen sumls=rsum(ls1-ls2)
summ sumls
global zero "sumls==0"
global one "sumls==1"
global two "sumls==2"
global subvars  "death sah sc12 sc3 sc45 lhqdg lhqhndA lhqO lhqnone lhqoth full part unemp sick retd keephse wkshft1 male age"
summ $subvars if $zero
summ $subvars if $one
summ $subvars if $two

*PARTIAL CORRELATIONS OF HEALTH VARIABLES WITH LIFESTYLES 
pcorr death $lifestyles
pcorr sah $lifestyles

*CHI-SQUARED TEST OF INDEPENDECE BETWEEN HEALTH VARIABLES AND LIFESTYLES*
foreach x of global lifestyles{
	tab `x' death , chi2
	}

foreach x of global lifestyles{
	tab `x' sah, chi2
	}

*GENERATE DUMMY VARIABLES EQUAL TO 1 IF THE UNDERLYING CAUSE OF DEATH IS IN ONE PARTICULAR CLASS OF DISEASE*
icd9 clean ucause, d p
icd9  generate u1=ucause, range(001/139)
label var u1 "infectious and parastic dis"
icd9  generate u2=ucause, range(140/239)
label var u2 "neoplasms"
icd9  generate u3=ucause, range(240/279)
label var u3 "endocrine, nutritional and metabolic dis and immunity disorders"
icd9  generate u4=ucause, range(280/289)
label var u4 "dis of the blood and blood-forming organs"
icd9  generate u5=ucause, range(290/319)
label var u5 " menatal disorder"
icd9  generate u6=ucause, range(320/389)
label var u6 "dis of the nervous sustem and sense organs"
icd9  generate u7=ucause, range(390/459)
label var u7 "dis of the circulatory system"
icd9  generate u8=ucause, range(460/519)
label var u8 "dis of the respiratory system"
icd9  generate u9=ucause, range(520/579)
label var u9 "dis of the digestive system"
icd9  generate u10=ucause, range(580/629)
label var u10 "dis of the genitourinary system"
icd9  generate u11=ucause, range(630/679)
label var u11 "complications of pregnancy, childbirth and the puerperium"
icd9  generate u12=ucause, range(680/709)
label var u12 "dis of the skin and subcutaneous tissue"
icd9  generate u13=ucause, range(710/739)
label var u13 "dis of the musculoskeletal system and connective tissue"
icd9  generate u14=ucause, range(740/759)
label var u14 "congenital anomalies"
icd9  generate u15=ucause, range(760/779)
label var u15 "certain conditions originating in the perinatal period"
icd9  generate u16=ucause, range(780/799)
label var u16 "symptoms, signs, and ill-defined conditions"
icd9  generate u17=ucause, range(800/999)
label var u17 "injury and poisoning"
icd9  generate u18=ucause, range(E800/E999)
label var u18 "supplementary classification of external causes of injury and poisoning"
icd9  generate u19=ucause, range(V01/V83)
label var u19 "supplementary classification of factors influencing health status and contact with health services"

gen cd=0 /*cd=0 if missing cause*/
replace cd=1 if u1==1
replace cd=2 if u2==1
replace cd=3 if u3==1
replace cd=4 if u4==1
replace cd=5 if u5==1
replace cd=6 if u6==1
replace cd=7 if u7==1
replace cd=8 if u8==1
replace cd=9 if u9==1
replace cd=10 if u10==1
replace cd=11 if u11==1
replace cd=13 if u12==1
replace cd=14 if u14==1
replace cd=15 if u15==1
replace cd=16 if u16==1
replace cd=17 if u17==1
replace cd=18 if u18==1
replace cd=19 if u19==1
    
*DISTRIBUTION OF CAUSES OF DEATH, BY SOCIAL CLASS
desc u1-u19
tab cd if death==1 
sort scgr 
by scgr: tab cd if death==1 

*DEATH RATES BY SOCIAL CLASSES, EDUCATION, GENDER AND SAH
global varlist "sc12 sc3 sc45 lhqdg lhqhndA lhqO lhqnone male sah"
foreach x of global varlist{
	proportion death, over(`x')
	}

/*Section 5.4: ECONOMETRIC MODELS*/
*DEFINE RIGHT HAND SIDE
global xvar1 "sc12 sc45 lhqdg lhqhndA lhqnone lhqoth part unemp sick retd keephse wkshft1 rural suburb ethwheur height male age age2"
global xvar2 "sc12 sc45 lhqdg lhqhndA lhqnone lhqoth widow divorce seprd single part unemp sick retd keephse wkshft1 wales north nwest yorks wmids emids anglia swest london scot rural suburb ethwheur housown hou height male age age2"
global smiv "smother mothsmo fathsmo bothsmo" 
global driv "alpa alma"

*ESTIMATE PROBIT MODEL FOR MORTALITY RISK: COMPARE DIFFERENT APPROACHES
*CALCULATE TEST FOR MISSPECIFACTION OF THE MODEL; DISPLAY INFORMATION CRITERIA
/*TABLE 5.1*/
probit death sah nsmoker alqprud $xvar2 $smiv $driv, nolog
estimates store m1
*RESET test
predict yhat, xb
gen yhat2=yhat^2
qui probit death sah nsmoker alqprud $xvar2 $smiv $driv yhat2
test yhat2=0
drop yhat yhat2

/*TABLE 5.2*/
probit death sah nsmoker alqprud $xvar1, nolog
estimates store m2
*RESET test
predict yhat, xb
gen yhat2=yhat^2
qui probit death sah nsmoker alqprud $xvar1 yhat2
test yhat2=0
drop yhat yhat2

estimates stats m1 m2 

*ESTIMATE MULTIVARIATE PROBIT MODEL WITH 4 EQUATIONS: COMPARE DIFFERENT APPROACHES
/*TABLE 5.3*/
mvprobit (death=sah nsmoker alqprud  $xvar2 $smiv $driv) (sah= nsmoker alqprud $xvar2 $smiv $driv) (nsmoker= $xvar2 $smiv $driv) (alqprud= $xvar2 $smiv $driv), dr(50)
estimates store m3
scalar logLmvp0=e(ll)
disp "logL= " logLmvp0
scalar q0=e(k)
disp "q= " q0

/*TABLE 5.4*/
mvprobit (death=sah nsmoker alqprud $xvar1) (sah= nsmoker alqprud $xvar2) (nsmoker=$xvar2 $smiv) (alqprud=$xvar2 $driv), dr(50)
estimates store m4
scalar logLmvp2=e(ll)
disp "logL= " logLmvp2
scalar q2=e(k)
disp "q= " q2
scalar nrho= e(nrho)

*CALCULATE LR TEST AND DISPLAY INFORMATION CRITERIA
scalar testLR =2*(logLmvp0- logLmvp2)
disp testLR
scalar qLR= q0-q2
disp "q= " qLR
disp chi2tail(qLR, testLR)

estimates stats m3 m4


*COMPUTE AVERAGE PARTIAL EFFECTS ON MORTALITY OUTCOME AFTER THE MULTIVARIATE PROBIT MODEL
/*TABLE 5.5*/
do APE_mvprobit.do

*TESTING EXOGENEITY
qui probit death sah nsmoker alqprud $xvar1
scalar logL1=e(ll)
qui probit sah nsmoker alqprud $xvar2
scalar logL2=e(ll)
qui probit nsmoker $xvar2 $smiv
scalar logL3=e(ll)
qui probit alqprud $xvar2 $driv
scalar logL4=e(ll)
scalar logL_restr=logL1+logL2+logL3+logL4
disp logL_restr
scalar testLR =2*(logLmvp2 - logL_restr)
disp testLR
disp chi2tail(nrho, testLR)
   
*AVERAGE PARTIAL EFFECTS ON MORTALITY OUTCOME AFTER UNIVARIATE PROBIT MODELS WITH AND WITHOUT SAH AND LIFESTYLE VARIABLES
/*TABLE 5.5*/
qui probit death sah nsmoker alqprud $xvar1
do APE_probit.do
qui probit death $xvar1
do APE_probit.do

log close


