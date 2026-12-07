version 12

* DISCLAIMER: The following code is provided as is and should be used at your own risk. 
* No user support is available.
*
* Andrew Jones, 2007, last updated 30 January 2012
*
*
* This program relates to the material described in Chapter 2 of the book 
* Jones, A.M., Rice, N., Bago d'Uva, T. & Balia, S. (2012)
* "Applied Health Economics. Second Edition", London: Routledge   


* PRELIMINARIES

clear all
set trace off
set more off

* Alter the following command to match the folder that you are using:
cd "c:\My Documents\Routledge book\2nd edition\programs\"

capture log close
log using "AHE_2ed_Ch2.log", replace

use "AHE_2ed_Ch_2.dta" , clear

*--------------------------------------------------------------------------------------
/*Section 2.1*/


describe
codebook, compact
summ

* SET INDIVIDUAL (i) AND TIME (t) INDEXES
xtset pid wavenum
sort pid wavenum


*DEFINE GLOBAL FOR VARIABLE LISTS
#delimit ;
global xvars " widowed nvrmar divsep deghdeg hndalev ocse hhsize nch04 
nch511 nch1218 age age2 age3 age4 yr9293 yr9394 yr9495 yr9596 yr9697 yr9798";
#delimit cr;



/* THE FOLLOWING COMMANDS CREATE INDICATORS OF WHETHER 
OBSERVATIONS ARE IN THE BALANCED AND UNBALANCED ESTIMATION SAMPLES */
#delimit ;
global xvarsm " widowed nvrmar divsep deghdeg hndalev ocse hhsize nch04 
nch511 nch1218 age age2 age3 age4 yr9293 yr9394 yr9495 yr9596 yr9697 yr9798 
lninc mlninc mwid mnvrmar mdivsep mhhsize mnch04 mnch511 mnch1218";
#delimit cr;
quietly oprobit hlstat $xvarsm, table cluster(pid) 
gen insampm = 0 
recode insampm 0 = 1 if e(sample) 
sort pid wavenum 
gen constant = 1 
by pid: egen Ti = sum(constant) if insampm == 1 
drop constant 

sort pid wavenum 
by pid: gen nextwavem = insampm[_n+1] 
gen allwavesm = . 
recode allwavesm . = 0 if Ti ~= 8 
recode allwavesm . = 1 if Ti == 8 
gen numwavesm = . 
replace numwavesm = Ti  

summ Ti nextwavem allwavesm numwavesm 

*---------------------------------------------------------------------------------------------
/* Section 2.2: TABLES & FIGURES FROM Contoyannis Jones & Rice (JAE, 2004) */

/* GRAPHICS-Males */

**Bar graphs of Health Status*** 
***change variable labels*** 
label variable sahex "hlstat=excellent" 
label variable sahgood "hlstat=good" 
label variable sahfair "hlstat=fair" 
label variable sahpoor "hlstat=poor" 
label variable sahvpoor "hlstat=very poor" 


/* FIGURES 2.1 and 2.2 */
set textsize 75 
graph bar sahex sahgood sahfair sahpoor sahvpoor if male==1, title("Bar chart for SAH, men") ylabel(0 0.1 0.2 0.3 0.4 0.5) 
graph export "fig2_1.eps", as(eps) preview(on) replace
sort wavenum 
graph bar sahex sahgood sahfair sahpoor sahvpoor if male==1, over(wavenum) title("Bar chart for SAH by wave, men") ///
 ylabel(0 0.1 0.2 0.3 0.4 0.5)
graph export "fig2_2.eps", as(eps) preview(on) replace

/* FIGURE 2.3 */
****obtain age groups for plots of self-assessed health*** 
gen healtab=1 
replace healtab =2 if age<36 & age>27 
replace healtab =3 if age<44 & age>35 
replace healtab =4 if age<52 & age>43 
replace healtab =5 if age<60 & age>51 
replace healtab =6 if age<68 & age>59 
replace healtab =7 if age<76 & age>67 
replace healtab =8 if age<84 & age>75 
replace healtab =9 if age>83 
tab healtab 
sort healtab 
graph bar sahex sahgood sahfair sahpoor sahvpoor if male==1 & wavenum==1, over(healtab) ///
 title("Bar chart for SAH by age group, wave1, men") ylabel(0 0.1 0.2 0.3 0.4 0.5 0.6)  
graph export "fig2_3.eps", as(eps) preview(on) replace

/* FIGURE 2.4 */
*create categorical variable corresponding to income percentiles* 
sort pid wavenum 
xtile incquim=meaninc if male==1,nquantiles(5) 
summ incquim 
graph bar sahex sahgood sahfair sahpoor sahvpoor if male==1, over(incquim) ///
  ti("Bar chart for SAH by quintile of meaninc, men") ylabel(0 0.1 0.2 0.3 0.4 0.5) 
graph export "fig2_4.eps", as(eps) preview(on) replace

/* FIGURE 2.5 */
*empirical distribution functions *
** this is the code from the 1st edition to obtain all groups on single graph**** 
cumul meaninc if male==1 & sahex==1,gen(cummalex) 
cumul meaninc if male==1 & sahgood==1,gen(cummalgd) 
cumul meaninc if male==1 & sahfair==1,gen(cummalfa) 
cumul meaninc if male==1 & sahpoor==1,gen(cummalpo) 
cumul meaninc if male==1 & sahvpoor==1,gen(cummalvp) 
graph twoway scatter cummalex cummalgd cummalfa cummalpo cummalvp meaninc, ///
   s(odp.T) ylab(0(.25)1)  ti("Empirical CDF's of meaninc, men")  

* 2nd edition uses alternative command distplot which is simpler and produces a clearer figure
distplot meaninc if male==1, over(hlstat) saving(dist_meaninc, replace)
graph export "fig2_5.eps", as(eps) preview(on) replace
  
/* FIGURE 2.6 */
*obtain categorical variable for educational attainment*
sort pid wavenum 
gen edatt=1 
replace edatt = 2 if ocse==1 
replace edatt = 3 if hndalev==1 
replace edatt = 4 if deghdeg==1  
tab edatt 
sort edatt 
graph bar sahex sahgood sahfair sahpoor sahvpoor if male==1, over(edatt) ///
  ti("Bar chart for SAH by education, men") ylabel(0 0.1 0.2 0.3 0.4 0.5) 
graph export "fig2_6.eps", as(eps) preview(on) replace
  
/* FIGURE 2.7 */
*histograms for current health given previous health *
***generate lagged self-assessed health variable
sort pid wavenum
quietly by pid: gen hstatlag=hlstat[_n-1]
sort hstatlag 
graph bar sahex sahgood sahfair sahpoor sahvpoor if male==1 & wavenum==2, over(hstatlag) ///
 ti("Bar chart for SAH by previous SAH, wave 2, men") ylabel(0 0.1 0.2 0.3 0.4 0.5 0.6)  
graph export "fig2_7.eps", as(eps) preview(on) replace


*---------------------------------------------------------------------------------
/* Section 2.3 TABULATING THE DATA */


/* TABLE II */

xttrans hlstat if male==1,i(pid) t(wavenum) freq
xttrans hlstat if male==0,i(pid) t(wavenum) freq


********Descriptives and construction of hypotheticals-Males******* 

/* CJR 2004 TABLE III */

* ALL AVAILABLE DATA 
summ $xvars 
*summ $xvars if male==1 
*summ $xvars if male==0 
* UNBALANCED ESTIMATION SAMPLE 
summ $xvars if insampm==1 
* BALANCED ESTIMATION SAMPLE 
summ $xvars if allwavesm==1 

/*  CJR TABLE IV */

tab hlstat if male==1 
gen count1=1 
replace count1 =10 if wavenum==2  
replace count1 =100 if wavenum==3 
replace count1 =1000 if wavenum==4 
replace count1 =10000 if wavenum==5 
replace count1 =100000 if wavenum==6 
replace count1 =1000000 if wavenum==7 
replace count1 =10000000 if wavenum==8 

* ALWAYS EXCELLENT/GOOD IN EIGHT YEARS 
gen hexgood=sahex==1|sahgood==1 
gen use=hexgood*count1 
sort pid 
egen tot=sum(use), by(pid) 
summ $xvars if (tot==11111111 & male==1) 
drop use tot  

* ALWAYS POOR/VERY POOR IN EIGHT YEARS
gen hpovpo=sahpoor==1|sahvpoor==1 
gen use=hpovpo*count1 
sort pid 
egen tot=sum(use), by(pid) 
summ $xvars if (tot==11111111 & male==1) 
drop use tot 

*SINGLE TRANSITION FROM EXCELLENT/GOOD IN EIGHT YEARS
gen use=hexgood*count1 
sort pid 
egen tot=sum(use), by(pid) 
summ $xvars if (tot==1|tot==11|tot==111|tot==1111|tot==11111|tot==111111|tot==1111111) & male==1 
tab tot if (tot==1|tot==11|tot==111|tot==1111|tot==11111|tot==111111|tot==1111111) & male==1 
drop use tot 

*SINGLE TRANSITION FROM POOR/VPOOR IN EIGHT YEARS
gen use=hpovpo*count1 
sort pid 
egen tot=sum(use), by(pid) 
summ $xvars if (tot==1|tot==11|tot==111|tot==1111|tot==11111|tot==111111|tot==1111111) & male==1 
tab tot if (tot==1|tot==11|tot==111|tot==1111|tot==11111|tot==111111|tot==1111111) & male==1 
drop use tot  

log close 



