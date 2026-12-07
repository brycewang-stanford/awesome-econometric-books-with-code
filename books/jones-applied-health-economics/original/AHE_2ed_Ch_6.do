version 12

* DISCLAIMER: The following code is provided as is and should be used at your own risk. 
* No user support is available.
*
* Silvia Balia, 2007, last updated 12 January 2012
*
* This program relates to the material described in Chapter 6 of the book 
* Jones, A.M., Rice, N., Bago d'Uva, T. & Balia, S. (2012)
* "Applied Health Economics. Second Edition", London: Routledge.  

* PRELIMINARIES


capture clear
clear all
set more off 

* Alter the following command to match the folder that you are using:
cd "c:\My Documents\Routledge book\2nd edition\programs\"

capture log close
log using AHE_2ed_Ch_6.log, replace

use AHE_2ed_Ch_6.dta, clear

*--------------------------------------------------------------------------------------
/*Section 6.3: DESCRIPTIVE STATISTICS*/
tab flagcode
global xvars "birthmth birthday birthyr seenmth seenday seenyr age death deathage agestrt exfag exfagan regfag sc12 sc3 sc45 lhqdg lhqoth lhqnone lhqO lhqA lhqhnd  rural married widow sepdiv single part unemp sick retd keephse wkshft1 housown hou suburb mothsmo fathsmo bothsmo smother male" 
describe $xvars

*--------------------------------------------------------------------------------------
/*Section 6.4: Survival Analysis using HALS*/
*DEFINE AGE AT STARTING SMOKING
gen agestart = . 
replace agestart = agestrt*10 

*DEFINE DUMMY FOR EVERSMOKER
drop if regfag==1 & agestart==0 /*drop individuals who reported to be current smokers but did not report age at starting*/
gen start=.  
replace start = 1 if agestart>0  
replace start = 0 if start==. 
label variable start "eversmoker"

*DEFINE DURATION VARIABLE FOR STARTING
gen starting=agestart if start==1 
replace starting=age if start==0 
label variable starting "number of years non-smoking"

*DEFINE DUMMY FOR QUITTERS
gen quit=. 
replace quit=1 if exfag==1&exfagan<98 
replace quit=0 if regfag==1 
    
*GENERATE DATA OF THE INTERVIEW 
gen seenmdy=mdy(seenmth, seenday, seenyr+1900) 
format seenmdy %d 

*GENERATE DATE OF BIRTH
generate birthmdy = mdy(birthmth,birthday,birthyr+1800) if birthyr>=87 
format birthmdy %d  
replace birthmdy =mdy(birthmth,birthday,birthyr+1900) if birthyr<87 
format birthmdy %d  
list birthmdy in 1/10 

*DEFINE YEAR OF STARTING
summ agestart if start==1,d 
gen startmdy=birthmdy+(agestart*365.25) if start==1 
replace startmdy=birthmdy+(17*365.25) if start==0  /*17 is the median age at starting*/
format startmdy %d 
gen strtyear=year(startmdy) 
gen year=strtyear-1904  /*Rescale year of starting: 1904 is the smallest year of starting*/
gen lnyear=ln(year) 

*GENERATE DURATION VARIABLE FOR QUITTING
gen sm_years=(seenmdy-startmdy)/365.25 if quit==0  /*current smokers*/
replace sm_years=(seenmdy-startmdy-(exfagan*365.25))/365.25 if quit==1 /*ever smoked at least 1 fag as long as 6 months*/
gen sm_years2=round(sm_years,1) 
drop  sm_years 
rename sm_years2 sm_years 

*GENERATE AGE AT CENSORING, AT APRIL 2005
generate ageATcens=( mdy(4,1,2005) - birthmdy) / 365.25 if death==0 

*GENERATE DURATION VARIABLE FOR LIFESPAN
gen lifespan = . 
replace lifespan = deathage if death==1 
replace lifespan = ageATcens if death==0 
label var lifespan "Survival time: censoring at April 2005" 

*CLEANING THE DATA
list serno sm_years regfag exfag exfagan birthmdy agestart start startmdy 
drop if sm_years<=0  /*delete negative and null years of smoking*/
drop if exfag==1&exfagan==.  /*delete ex smokers if didn't declare how long ago they quitted*/
drop if exfag==1 & agestart==0  /*delete ex smokers if didn't declare age at starting*/

*--------------------------------------------------------------------------------------
/*Section 6.5: DESCRIPTIVE STATISTICS*/
summ $xvars start quit starting sm_years lifespan 
summ age if death==0
summ deathage if death==1,d

*Section 6.6: DURATION MODEL  for SMOKING INITITATION
*NON-PARAMETRIC ANALYSIS
tab start
summ starting, d
stset starting, failure(start) /**/ 
stsum 
stdes 

/*Figure 6.1*/
sts graph, title("Kaplan-Meier Survival") saving(KMsurv_start, replace) 
sts graph, hazard title("Kaplan-Meier Hazard")  saving(KMhaz_start, replace) 
sts graph, na title("Nelson-Aalen cumulative Hazard")  saving(NAcumhaz_start, replace) 
gr combine "KMsurv_start"  "KMhaz_start" "NAcumhaz_start", iscale(0.6) saving(startingNP, replace) 

/***PARAMETRIC ANALYSIS***/
gen lnage=ln(age)
*DEFINE GLOBAL OF REGRESSORS
global xstart "sc12 sc45 lhqdg lhqhndA lhqnone lhqoth rural suburb mothsmo fathsmo bothsmo smother  male lnage" 

*INFORMATION CRITERIA and COX SNELL RESIDUALS TEST 
/*Exponential*/
stset, clear 
qui stset starting, failure(start)  
qui streg $xstart, d(exp) time 
estimates store exp
predict double cs, csnell 
stset, clear 
qui stset cs, failure (start) 
qui sts gen km=s 
qui gen double H=-ln(km) 
qui line H cs cs, sort title("Exponential") leg(off)  ylabel(0 (0.5)3) ytitle("Cumulative Hazard", size(small) margin(medsmall))xtitle(Cox-Snell Residuals, size(small) margin(medsmall))saving("ExpCSstart",replace) 

/*Weibull*/ 
stset, clear 
qui stset starting, failure(start) 
qui streg $xstart, d(w) time 
estimates store weibull
predict double cs2, csnell 
stset, clear 
qui stset cs2, failure (start) 
qui sts gen km2=s 
qui gen double H2=-ln(km2) 
qui line H2 cs2 cs2, sort title("Weibull") leg(off)  ylabel(0 (0.5)3)ytitle("Cumulative Hazard", size(small) margin(medsmall)) xtitle(Cox-Snell Residuals, size(small) margin(medsmall)) saving("WeibCSstart",replace) 

/*Log-normal*/
stset, clear 
qui stset starting, failure(start) 
qui streg $xstart, d(lognormal) 
estimates store logN
predict double cs3, csnell 
stset, clear 
qui stset cs3, failure (start)  
qui sts gen km3=s 
qui gen double H3=-ln(km3) 
qui line H3 cs3 cs3, sort title("logNormal")leg(off)  ylabel(0 (0.5)3)   ytitle("Cumulative Hazard", size(small) margin(medsmall)) xtitle(Cox-Snell Residuals, size(small) margin(medsmall)) saving("LogNormalCSstart", replace) 

/*Log-logistic*/
stset, clear 
qui stset starting, failure(start)  
qui streg $xstart, d(loglogistic) 
estimates store logL
predict double cs4, csnell 
stset, clear 
qui stset cs4, failure (start) 
qui sts gen km4=s 
qui gen double H4=-ln(km4) 
qui line H4 cs4 cs4, sort title("logLogistic") ylabel(0 (0.5)3) legend( off)ytitle("Cumulative Hazard", size(small) margin(medsmall)) xtitle(Cox-Snell Residuals, size(small) margin(medsmall)) saving("LogLogisticCSstart", replace) 
drop cs km H cs2 km2 H2 cs3 km3 H3 cs4 km4 H4
/*FIGURE 6.1*/
gr combine "ExpCSstart" "WeibCSstart" "LogNormalCSstart" "LogLogisticCSstart", iscale(0.6) imargin(1 10 1 10) graphregion(margin(l=2 r=2)) saving("CoxSnell_start", replace)  
/*Table 6.1*/
estimates stats exp weibull logN logL
drop _est*

/*TABLE 6.2*/
stset, clear 
qui stset starting, failure(start) 
streg $xstart, d(loglogistic) nolog 

predict median_start, median time 
predict mean_start, mean time 
summ mean_start median_start 
drop mean_start median_start 

/*FIGURE 6.2*/
stcurve, survival title("LogLog Survivor") saving(logLsurv_start, replace) 
stcurve, hazard title("LogLog Hazard") saving(logLhaz_start, replace) 
stcurve, cumhaz title("LogLogCumulative Hazard") saving(logLcumhaz_start, replace) 
gr combine "logLsurv_start" "logLhaz_start" "logLcumhaz_start", iscale(0.6) saving(startingP, replace)

*ANALYSIS FOR THE SUB-SAMPLE OF 'STARTERS' 
/*Exponential*/
stset, clear
qui stset starting if start==1, failure(start) 
qui streg $xstart, d(exp) time
estimates store exp
predict double cs, csnell
stset,clear
qui stset cs if start==1, failure(start)
qui sts gen km=s
qui gen double H=-ln(km)
qui line H cs cs,sort title("Exponential" )leg(off) ytitle("Cumulative Hazard", size(small) margin(medsmall)) xtitle(Cox-Snell REsiduals, size(small) margin(medsmall)) saving("ExpCSstart1",replace)
estimates stats exp

/*Weibull*/
stset, clear 
qui stset starting if start==1, failure(start) 
qui streg $xstart, d(w) time 
estimates store weibull
predict double cs2, csnell 
stset, clear 
qui stset cs2 if start==1, failure (start) 
qui sts gen km2=s 
qui gen double H2=-ln(km2) 
qui line H2 cs2 cs2, sort title("Weibull") leg(off)  ytitle("Cumulative Hazard", size(small) margin(medsmall)) xtitle(Cox-Snell Residuals, size(small) margin(medsmall)) saving("WeibCSstart1",replace) 

/*log-normal*/
stset, clear 
qui stset starting if start==1, failure(start) 
qui streg $xstart , d(lognormal) 
estimates store logN
predict double cs3, csnell 
stset, clear 
qui stset cs3 if start==1, failure (start)  
qui sts gen km3=s 
qui gen double H3=-ln(km3) 
qui line H3 cs3 cs3, sort title("logNormal")leg(off)   ytitle("Cumulative Hazard", size(small) margin(medsmall)) xtitle(Cox-Snell Residuals, size(small) margin(medsmall)) saving("LogNormalCSstart1", replace) 

/*log-logistic*/
stset, clear 
qui stset starting if start==1, failure(start)  
qui streg $xstart, d(loglogistic) 
estimates store logL
predict double cs4, csnell 
stset, clear 
qui stset cs4 if start==1, failure (start) 
qui sts gen km4=s 
qui gen double H4=-ln(km4) 
qui line H4 cs4 cs4, sort title("logLogistic")  legend( off)ytitle("Cumulative Hazard", size(small) margin(medsmall)) xtitle(Cox-Snell Residuals, size(small) margin(medsmall)) saving("LogLogisticCSstart1", replace) 
drop cs km H cs2 km2 H2 cs3 km3 H3 cs4 km4 H4

/*FIGURE 6.4*/
gr combine "ExpCSstart1" "WeibCSstart1" "LogNormalCSstart1" "LogLogisticCSstart1", iscale(0.6) imargin(1 10 1 10) graphregion(margin(l=2 r=2)) saving("CoxSnell_start1", replace) 

/*Table 6.3*/
estimates stats exp weibull logN logL

/*Table 6.4*/
stset, clear
qui stset starting if start==1, failure(start) 
stdes
streg $xstart, d(loglogistic) nolog

predict median_start, median time 
predict mean_start, mean time 
summ mean_start median_start 
drop mean_start median_start 

/*FIGURE 6.5*/
stcurve, survival title("LogLog Survivor ") saving(logLsurv_start1, replace) 
stcurve, hazard title("LogLog Hazard ") saving(logLhaz_start1, replace) 
stcurve, cumhaz title("LogLogCumulative Hazard ") saving(logLcumhaz_start1, replace) 
gr combine "logLsurv_start1" "logLhaz_start1" "logLcumhaz_start1", iscale(0.6) saving(startingP1, replace)


*DURATION MODEL FOR SMOKING CESSATION
*NON-PARAMETRIC ANALYSIS
tab quit
summ sm_years,d
stset, clear 
stset sm_year, failure(quit)
stsum 
stdes 

/*FIGURE 6.6*/
sts graph, title("Kaplan-Meier Survival") saving(KMsurv_quit,replace) 
sts graph, hazard title("Kaplan-Meier Hazard") saving(KMhazard_quit,replace) 
sts graph, na  ylab(0(1)3) title("Nelson-Aalen Cum. Hazard") saving(NAcumhaz_quit, replace) 
gr combine "KMsurv_quit" "KMhazard_quit" "NAcumhaz_quit", iscale(0.6) saving(quittingNP,replace)

*Parametric analysis
global xquit "sc12 sc45 lhqdg lhqhndA lhqnone lhqoth  widow sepdiv single part unemp sick retd keephse wkshft1 rural suburb housown hou mothsmo fathsmo bothsmo smother male lnage lnyear"

/*Exponential*/
stset, clear 
qui stset sm_year, failure(quit) 
qui streg $xquit, d(exp) time 
estimates store exp
predict double cs, csnell 
stset, clear 
qui stset cs, failure(quit) 
qui sts gen km=s 
qui gen double H=-ln(km) 
qui line H cs cs, sort title("Exponential") leg(off)  ylabel(0 (0.5)3) ytitle("Cumulative Hazard", size(small) margin(medsmall))xtitle(Cox-Snell Residuals, size(small) margin(medsmall))saving("ExpCSquit",replace) 
/*Weibull*/
stset, clear 
qui stset sm_year, failure(quit)
qui streg $xquit, d(w) time 
estimates store weibull
predict double cs2, csnell 
stset, clear 
qui stset cs2, failure (quit) 
qui sts gen km2=s 
qui gen double H2=-ln(km2) 
qui line H2 cs2 cs2, sort title("Weibull") leg(off)  ylabel(0 (0.5)3)ytitle("Cumulative Hazard", size(small) margin(medsmall)) xtitle(Cox-Snell Residuals, size(small) margin(medsmall)) saving("WeibCSquit",replace) 
/*Log-Normal*/
stset, clear 
qui stset sm_year, failure(quit) 
qui streg $xquit, d(lognormal) 
estimates store logN
predict double cs3, csnell 
stset, clear 
qui stset cs3, failure (quit)  
qui sts gen km3=s 
qui gen double H3=-ln(km3) 
qui line H3 cs3 cs3, sort title("logNormal")leg(off)  ylabel(0 (0.5)3)   ytitle("Cumulative Hazard", size(small) margin(medsmall)) xtitle(Cox-Snell Residuals, size(small) margin(medsmall)) saving("LogNormalCSquit", replace) 
/*Log-Logistic*/
stset, clear 
qui stset sm_year, failure(quit) 
qui streg $xquit, d(loglogistic) 
estimates store logL
predict double cs4, csnell 
stset, clear 
qui stset cs4, failure (quit) 
qui sts gen km4=s 
qui gen double H4=-ln(km4) 
qui line H4 cs4 cs4, sort title("logLogistic") ylabel(0 (0.5)3) legend( off)ytitle("Cumulative Hazard", size(small) margin(medsmall)) xtitle(Cox-Snell Residuals, size(small) margin(medsmall)) saving("LogLogisticCSquit", replace) 
drop cs km H cs2 km2 H2 cs3 km3 H3 cs4 km4 H4

/*FIGURE 6.7*/
gr combine "ExpCSquit" "WeibCSquit" "LogNormalCSquit" "LogLogisticCSquit", iscale(0.6) imargin(1 10 1 10) graphregion(margin(l=2 r=2)) saving("CoxSnell_quit", replace) 

/*TABLE 6.5*/
estimates stats exp weibull logN logL
drop  _est_*

/*TABLE 6.6*/
stset, clear
qui stset sm_year, failure(quit)
streg $xquit, d(weibull) time nolog

predict median_quit1, median time 
predict mean_quit1, mean time 
summ mean_quit1 median_quit1 
drop mean_quit1 median_quit1    

/*FIGURE 6.8*/
stcurve, survival title("Weibull Survival") saving(wsurv_quit1, replace) 
stcurve, hazard title("Weibull Hazard") saving(wH_quit1, replace) 
stcurve, cumhaz title("Weibull Cumulative Hazard") saving(wcumH_quit1, replace) 
gr combine "wsurv_quit1" "wH_quit1" "wcumH_quit1", iscale(0.6) saving("quittingP", replace) 
    
*DURATION MODEL FOR LIFESPAN
*NON-PARAMETRIC ANALYSIS
summ lifespan, d

/*FIGURE 6.9*/
pnorm lifespan, saving("pnorm", replace)

stset, clear
stset lifespan, failure(death) enter(age) 
stsum 
stdes 
summ age

/*FIGURE 6.10*/
sts graph, title("Kaplan-Meier Survivor") saving(KMsurv_ls, replace) 
sts graph, hazard   title("Kaplan-Meier Hazard") saving(KMhazard_ls, replace) 
sts graph, na  title("Nelson-Aalen Cum. Hazard") saving(NAcumhaz_ls, replace) 
gr combine "KMsurv_ls" "KMhazard_ls" "NAcumhaz_ls", iscale(0.6) saving(lifespanNP, replace)

*PARAMETRIC ANALYSIS
replace quit=0 if quit==.
global xls "sc12 sc45 lhqdg lhqhndA lhqnone lhqoth  part unemp sick retd keephse wkshft1  rural suburb male lnage start quit" 

/*Exponential*/
stset, clear 
qui stset lifespan, failure(death) enter(age) 
qui streg $xls , d(exp) time 
estimates store exp
predict double cs, csnell 
stset, clear 
qui stset cs, failure(death) 
qui sts gen km=s 
qui gen double H=-ln(km) 
qui line H cs cs, sort title("Exponential") leg(off)  /*ylabel(0 (0.5)3)*/ ytitle("Cumulative Hazard", size(small) margin(medsmall))xtitle(Cox-Snell Residuals, size(small) margin(medsmall))saving("ExpCSls",replace) 
/*Weibull*/
stset, clear 
qui stset lifespan, failure(death) enter(age) 
qui streg $xls , d(w) time 
estimates store weibull
predict double cs2, csnell 
stset, clear 
qui stset cs2, failure(death) 
qui sts gen km2=s 
qui gen double H2=-ln(km2) 
qui line H2 cs2 cs2, sort title("Weibull") leg(off)  /*ylabel(0 (0.5)3)*/ ytitle("Cumulative Hazard", size(small) margin(medsmall)) xtitle(Cox-Snell Residuals, size(small) margin(medsmall)) saving("WeibCSls",replace) 
/*Log-Normal*/
stset, clear 
qui stset lifespan, failure(death) enter(age) 
qui streg $xls , d(lognormal) 
estimates store logN
predict double cs3, csnell 
stset, clear 
qui stset cs3, failure(death) 
qui sts gen km3=s 
qui gen double H3=-ln(km3) 
qui line H3 cs3 cs3, sort title("logNormal")leg(off)  /*ylabel(0 (0.5)3)*/   ytitle("Cumulative Hazard", size(small) margin(medsmall)) xtitle(Cox-Snell Residuals, size(small) margin(medsmall)) saving("LogNormalCSls", replace) 
/*Log-Logistic*/
stset, clear 
qui stset lifespan, failure(death) enter(age) 
qui streg $xls , d(loglogistic) 
estimates store logL
predict double cs4, csnell 
stset, clear 
qui stset cs4, failure(death)
qui sts gen km4=s 
qui gen double H4=-ln(km4) 
qui line H4 cs4 cs4, sort title("logLogistic") /*ylabel(0 (0.5)3)*/ legend( off)ytitle("Cumulative Hazard", size(small) margin(medsmall)) xtitle(Cox-Snell Residuals, size(small) margin(medsmall)) saving("LogLogisticCSls", replace)
/*Gompertz*/
stset, clear 
qui stset lifespan, failure(death)  enter(age) 
qui streg $xls , d(gompertz) 
estimates store gompertz
predict double cs5, csnell 
stset, clear 
qui stset cs5, failure(death)
qui sts gen km5=s 
qui gen double H5=-ln(km5) 
qui line H5 cs5 cs5, sort title("Gompertz") /*ylabel(0 (0.5)3)*/ legend( off)ytitle("Cumulative Hazard", size(small) margin(medsmall)) xtitle(Cox-Snell Residuals, size(small) margin(medsmall)) saving("GompertzCSls", replace) 
drop cs km H cs2 km2 H2 cs3 km3 H3 cs4 km4 H4  cs5 km5 H5

/*FIGURE 6.11*/
gr combine "ExpCSls" "WeibCSls" "LogNormalCSls" "LogLogisticCSls" "GompertzCSls", iscale(0.6) imargin(1 10 1 10) graphregion(margin(l=2 r=2)) saving("CoxSnell_ls", replace) 

/*TABLE 6.7*/
estimates stats exp weibull logN logL gompertz
drop  _est_*

/*TABLE 6.8*/
stset, clear
stset lifespan, failure(death) enter(age)
streg $xls, d(gompertz) nohr nolog

/*TABLE 6.9*/
streg, hr

predict median_ls, median time 
summ median_ls
drop median_ls

/*FIGURE 6.12*/
stcurve, survival title("Gompertz Survivor") saving(gsurv_ls, replace) 
stcurve, hazard title("Gompertz Hazard") saving(gH_ls, replace) 
stcurve, cumh title("Gompertz Cumulative Hazard") saving(gcumH_ls, replace) 
gr combine "gsurv_ls"  "gH_ls" "gcumH_ls", iscale(0.6) saving(lifespanPG,replace) 

log close 

