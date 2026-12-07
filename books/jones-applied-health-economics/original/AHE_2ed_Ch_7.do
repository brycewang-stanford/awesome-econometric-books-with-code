version 12

* DISCLAIMER: The following code is provided as is and should be used at your own risk. 
* No user support is available.
*
* Nigel Rice, 2007, last updated 12 January 2012
*
*
* This program relates to the material described in Chapter 7 of the book 
* Jones, A.M., Rice, N., Bago d'Uva, T. & Balia, S. (2012)
* "Applied Health Economics. Second Edition", London: Routledge.  

* To run this do-file (main file) in Stata the user must:
*     1) Install the user-written commands pgmhaz8 and hshaz 
*     using “ssc install”. 


* PRELIMINARIES

clear 
clear matrix
set trace off 
set more off 
program drop _all 

* Alter the following command to match the folder that you are using:
cd "c:\My Documents\Routledge book\2nd edition\programs\"

capture log close
log using "AHE_2ed_Ch7.log", replace

use "AHE_2ed_Ch_7.dta", clear  /*Note: The preliminary data cleaning process has already been done in this data set*/

/* Analysis for males only */

drop if male ~= 1 


*-----------------------------------------------------------------------------------------------*
* Section 7.2: Summarising the data *
/* Note most of the preliminary recodiing of data has been performed on this data set */


/* Summarise Labour Market Transitions */

forvalues j=1(1)12 {
 table jbstat if wavenum == `j' 
 }

 
/* summarise data by retirement status */

global summvars "retired hlltyes sah4ex sah4gvg sah4fair sah4vpp shlltyes ssah4ex ssah4gvg ssah4fair ssah4vpp m2lnhinc HseOwn HseMort HseRent HseAuthAss marcoup deghdeg hndalev ocse everppenr everemppr privcomp0 civlocgov jbsecto0 lspjb"

summ $summvars 
bysort retired: summ $summvars



*-----------------------------------------------------------------------------------------------*
*Section 7.3: Endogeneity of Health*


/* Estimate health stock */
/* Ordered Probit to generate latent self-assessed health variable */

oprobit hlstatc4 hlparms hlpsee hlphear hlpskin hlpchest hlpheart hlpstom hlpdiab hlpanx hlpalch hlpepil hlpmigr hlpothr 
predict sahlat if e(sample), xb

sort pid wavenum 
by pid: gen lsahlat = sahlat[_n-1] 
by pid: gen lhlltyes = hlltyes[_n-1]
by pid: gen sahlat0 = sahlat[1] 
by pid: gen hlltyes0 = hlltyes[1]

*-------------------------------------------------------------------------------------------------*
* Section 7.4: Empirical approach to duration modelling *

/* Descriptive analysis */

xtset pid wavenum
xtdes, patterns(20)


/* Use age dummies for underlying baseline hazard */ 

/* stset etc */

sort pid wavenum 
drop age0 
by pid: gen age0=age[1]
gen time = age0+wavenum-1


/* drop individuals over state retirement age */

drop if time >= 65 | age >= 65

/* note: can set origin = 50 but get same results without specifying origin */
gen risk50 = 50 

/* Set failure time data */
stset time, id(pid) failure(retired == 1) origin(risk50) enter(age0) 
table _t _d 
table _d lhlltyes 


/* Kaplan-Meier estimates */
/* Life tables for health limitations */

 
ltable _t (_d) , by(hlltyes0) test tvid(pid) failure 

sts graph, by(hlltyes0) l1title("Proportion not retired") plot1(lpattern(dash)) noshow 


*--------------------------------------------------------------------------------------------------------------*
*Section 7.5: Stock sampling and discrete-time hazard analysis*

/* JENKIN'S .ado file for discrete time proportional hazards models */
/* NB: pgmhaz8 command only works for values of deadvar = 0 or 1  */
/* Need to remove missing data */

sort pid wavenum 

/* Men */

tabulate age, gen(aged)

forvalues i=1(1)15 {
  local k = 49 + `i'
  rename aged`i' age`k'
  }

drop  if _d == .
  
global xvars "lspjb marcoup deghdeg hndalev ocse lHseMort lHseAuthAss lHseRent m2lnhinc everppenr everemppr privcomp0 civlocgov0 jbsecto0 NorthE NorthW SouthW London Midland Scot Wales" 

cloglog _d lhlltyes hlltyes0 shlltyes $xvars age53-age64 , nolog eform 
estat ic
glm _d lhlltyes hlltyes0 shlltyes $xvars age53-age64 , f(bin) l(cloglog) eform 
xtcloglog _d lhlltyes hlltyes0 shlltyes $xvars age53-age64 , re nolog eform 
estat ic
pgmhaz8 lhlltyes hlltyes0 shlltyes $xvars age53-age64 , i(pid) d(_d) s(_t) nobeta0 nolog eform
estat ic
hshaz lhlltyes hlltyes0 shlltyes $xvars age53-age64 , i(pid) d(_d) s(_t) nobeta0 nolog eform
estat ic
pgmhaz8 lsahlat sahlat0 slatsah $xvars age53-age64 , i(pid) d(_d) s(_t) nobeta0 nolog eform
estat ic

/* Conditional estimation (conditional on not having a health limitation at wave 1) */

drop if hlltyes0 == 1 

pgmhaz8 lhlltyes shlltyes $xvars age53-age64 , i(pid) d(_d) s(_t) eform 
estat ic
cloglog _d lhlltyes shlltyes $xvars age53-age64 , eform 
estat ic
xtcloglog _d lhlltyes shlltyes $xvars age53-age64 , re eform 
estat ic
hshaz lhlltyes shlltyes $xvars age53-age64 , i(pid) d(_d) s(_t) eform
estat ic

log close 


