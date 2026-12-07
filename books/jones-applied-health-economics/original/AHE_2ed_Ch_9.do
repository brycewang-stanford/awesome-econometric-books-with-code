version 12

* DISCLAIMER: The following code is provided as is and should be used at your own risk. 
* No user support is available.
*
* Andrew Jones, 2007, last updated 12 January 2012 
*
*
* This program relates to the material described in Chapter 9 of the book 
* Jones, A.M., Rice, N., Bago d'Uva, T. & Balia, S. (2012)
* "Applied Health Economics. Second Edition", London: Routledge.  


* PRELIMINARIES

clear
set trace off
set more off


* Alter the following command to match the folder that you are using:
cd "c:\My Documents\Routledge book\2nd edition\programs\"

capture log close
log using "AHE_2ed_Ch9.log", replace

use "AHE_2ed_Ch_2.dta" , clear


* SET INDIVIDUAL (i) AND TIME (t) INDEXES
xtset pid wavenum
sort pid wavenum



*------------------------------------------------------------------------------
* Section 9.1: CHECK AND RECODE DEPENDENT VARIABLE (HLLT)
summ hllt
tab hllt
clonevar hprob=hllt
recode hprob -9=.
recode hprob -1=.
recode hprob 2=0
summ hprob

*DEFINE GLOBAL FOR VARIABLE LISTS
#delimit ;
* LIST OF Xit;
global xvars "male widowed nvrmar divsep deghdeg hndalev 
ocse hhsize nch04 nch511 nch1218 age age2 age3 nonwhite lninc
prof mantech skillmn ptskill unskill armed";

global xvars_f "i.male i.widowed i.nvrmar i.divsep i.deghdeg i.hndalev 
i.ocse hhsize nch04 nch511 nch1218 c.age c.age#c.age c.age#c.age#c.age i.nonwhite lninc
i.prof i.mantech i.skillmn i.ptskill i.unskill i.armed";
#delimit cr;


/* THE FOLLOWING COMMANDS CREATE INDICATORS OF WHETHER 
OBSERVATIONS ARE IN THE BALANCED AND UNBALANCED ESTIMATION SAMPLES */

quietly probit hprob $xvars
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

* DEFINE A GLOBAL FOR THE DEPEPENDENT VARIABLE;
clonevar y=hprob

xtsum y $xvars
xtsum y $xvars if allwavesm==1

*--------------------------------------------------------------------------------
*Section 9.2: STATIC & DYNAMIC NONLINEAR PANEL DATA MODELS


****************STATIC ************************


* LIST OF Xit PLUS MUNDLAK SPECIFICATION;
*by pid: egen mlninc=mean(lninc) - already specified in dataset*
by pid: egen mself=mean(selfemp)
by pid: egen munemp=mean(unemp)
by pid: egen mret=mean(retired)
by pid: egen mmat=mean(matleave)
by pid: egen mcare=mean(famcare)
by pid: egen mstdt=mean(student)
by pid: egen msick=mean(ltsick)
by pid: egen mprof=mean(prof)
by pid: egen mman=mean(mantech)
by pid: egen mskmn=mean(skillmn)
by pid: egen mptsk=mean(ptskill)
by pid: egen munsk=mean(unskill)
by pid: egen marm=mean(armed)


/* Adding only mlninc to covariates for estimation*/
global xvarm "$xvars mlninc"
global xvarm_f "$xvars_f mlninc"

* POOLED PROBIT - DPROBIT USED TO OBTAIN APEs 
* USING ROBUST INFERENCE TO ALLOW FOR CLUSTERING WITHIN "i"

*dprobit y $xvars, robust cluster(pid)
probit y $xvars, robust cluster(pid)
quietly probit y $xvars_f, robust cluster(pid)
margins, dydx(*)

*dprobit y $xvars if allwavesm==1, robust cluster(pid)
probit y $xvars if allwavesm==1, robust cluster(pid)
#delimit ;
global xvars_f "i.male i.widowed i.nvrmar i.divsep i.deghdeg i.hndalev 
i.ocse hhsize nch04 nch511 nch1218 c.age c.age#c.age c.age#c.age#c.age i.nonwhite lninc
i.prof i.mantech i.skillmn i.ptskill i.unskill";
#delimit cr;
quietly probit y $xvars_f if allwavesm==1, robust cluster(pid)
margins, dydx(*)
#delimit ;
global xvars_f "i.male i.widowed i.nvrmar i.divsep i.deghdeg i.hndalev 
i.ocse hhsize nch04 nch511 nch1218 c.age c.age#c.age c.age#c.age#c.age i.nonwhite lninc
i.prof i.mantech i.skillmn i.ptskill i.unskill i.armed";
#delimit cr;

* MUNDLAK:
*dprobit y $xvarm, robust cluster(pid)
probit y $xvarm, robust cluster(pid)
quietly probit y $xvarm_f, robust cluster(pid)
margins, dydx(*)

*dprobit y $xvarm if allwavesm==1, robust cluster(pid)
probit y $xvarm if allwavesm==1, robust cluster(pid)
*quietly probit y $xvarm_f if allwavesm==1, robust cluster(pid)
*margins, dydx(*)

* PANEL RANDOM EFFECTS (RE) PROBIT 
xtprobit y $xvars_f
margins, dydx(*) predict(pu0)

quadchk
xtprobit y $xvars if allwavesm==1, intp(24)


* RE MODEL WITH MUNDLAK
xtprobit y $xvarm, intp(24)

xtprobit y $xvarm if allwavesm==1, intp(24)


* CONDITIONAL ("FIXED EFFECTS") LOGIT MODEL (FE)
clogit y $xvars, group(pid)
clogit y $xvars if allwavesm==1, group(pid)


********** DYNAMIC ***************

* VARIABLES TO PREDICT ATTRITION IN IPW APPROACH

**** Generate wave one time-invariant variables               **** 
sort pid wavenum 
#delimit ;
foreach X of varlist male widowed nvrmar divsep deghdeg hndalev ocse hhsize nch04 
nch511 nch1218 age age2 age3 nonwhite
selfemp unemp retired matleave famcare student ltsick
prof mantech skillmn ptskill unskill  armed 
lninc hlghq1 hprob { ;
by pid: gen `X't1 = `X'[1] ;
} ;

**** Generate t-1 variables for x-sectional probits           **** 
#delimit ;
sort pid wavenum ;
foreach X of varlist male widowed nvrmar divsep deghdeg hndalev ocse hhsize nch04 
nch511 nch1218 age age2 age3 nonwhite
selfemp unemp retired matleave famcare student ltsick
prof mantech skillmn ptskill unskill  armed 
lninc hlghq1 hprob sahex sahfair sahpoor sahvpoor { ;
by pid: gen `X't_1 = `X'[_n-1] ;
} ;

global z1 "malet1 widowedt1 nvrmart1 divsept1 deghdegt1 hndalevt1 ocset1 hhsizet1 nch04t1 
nch511t1 nch1218t1 aget1 age2t1 age3t1 nonwhitet1
selfempt1 unempt1 retiredt1 matleavet1 famcaret1 studentt1 ltsickt1
proft1 mantecht1 skillmnt1 ptskillt1 unskillt1  armedt1 
lninct1 hlghq1t1 hprobt1 sexzero sfazero spozero svpzero";


* LIST OF Xit INCLUDING H(t-1);
global xvard "hprobt_1 male widowed nvrmar divsep deghdeg hndalev 
ocse hhsize nch04 nch511 nch1218 age age2 age3 nonwhite
prof mantech skillmn ptskill unskill armed 
lninc";

global xvard_f "i.hprobt_1 i.male i.widowed i.nvrmar i.divsep i.deghdeg i.hndalev 
i.ocse hhsize nch04 nch511 nch1218 c.age c.age#c.age c.age#c.age#c.age i.nonwhite
i.prof i.mantech i.skillmn i.ptskill i.unskill i.armed 
lninc";


* GLOBAL FOR MUNDLAK-WOOLDRIDGE SPECIFICATION OF ai;
global xvarw "hprobt_1 male widowed nvrmar divsep deghdeg hndalev 
ocse hhsize nch04 nch511 nch1218 age age2 age3 nonwhite lninc 
prof mantech skillmn ptskill unskill armed 
hprobt1 mlninc";

global xvarw_f "i.hprobt_1 i.male i.widowed i.nvrmar i.divsep i.deghdeg i.hndalev 
i.ocse hhsize nch04 nch511 nch1218 c.age c.age#c.age c.age#c.age#c.age i.nonwhite lninc 
i.prof i.mantech i.skillmn i.ptskill i.unskill i.armed 
i.hprobt1 mlninc";
#delimit cr;


sort pid wavenum

* POOLED PROBIT - DPROBIT USED TO OBTAIN APEs
* USING ROBUST INFERENCE TO ALLOW FOR CLUSTERING WITHIN "i"

*dprobit y $xvard, robust cluster(pid)
probit y $xvard, robust cluster(pid)
quietly probit y $xvard_f, robust cluster(pid)
margins, dydx(*)

*dprobit y $xvard if allwavesm==1, robust cluster(pid)
probit y $xvard if allwavesm==1, robust cluster(pid)
*quietly probit y $xvard_f if allwavesm==1, robust cluster(pid)
*margins, dydx(*)

*dprobit y $xvarw, robust cluster(pid)
probit y $xvarw, robust cluster(pid)
quietly probit y $xvarw_f, robust cluster(pid)
margins, dydx(*)

*dprobit y $xvarw if allwavesm==1, robust cluster(pid)
probit y $xvarw if allwavesm==1, robust cluster(pid)
*quietly probit y $xvarw_f if allwavesm==1, robust cluster(pid)
*margins, dydx(*)


* PANEL RE PROBIT 
xtprobit y $xvard, intp(24)

xtprobit y $xvard if allwavesm==1, intp(24)


* RE MODEL WITH MUNDLAK-WOOLDRIDGE
xtprobit y $xvarw_f, intp(24)
margins, dydx(*) predict(pu0)

xtprobit y $xvarw if allwavesm==1, intp(24)



/* STEWART'S CODE FOR HECKMAN ESTIMATOR OF DYNAMIC PROBIT

#delimit ;
global z0 "malet1 widowedt1 nvrmart1 divsept1 deghdegt1 hndalevt1 ocset1 hhsizet1 nch04t1 
nch511t1 nch1218t1 aget1 age2t1 age3t1 nonwhitet1
proft1 mantecht1 skillmnt1 ptskillt1 unskillt1  armedt1 
lninct1"; 

#delimit cr;


* Redpace command for random effects dynamic probit 
* findit redpace

replace hprobt_1=0 if wavenum==1
redpace y $xvard ($z0) if allwavesm==1, i(pid) t(wavenum) rep(50) noauto

*/

/* EXTENSIONS

* Orme's 2-step estimator for Heckman dynamic REP model
quietly probit y $z0 if wavenum==1
predict xb1, xb
gen imr=(2*y-1)*normalden(xb1)/normal((2*y-1)*xb1)
by pid: gen imr0=imr[1]
xtprobit y $xvarw imr0 if wavenum>1


* Arulampalam & Stewart's (2009) approach using gllamm
gen dfst=0
replace dfst=1 if wavenum==1
foreach var of varlist $xvarm {
gen d`var'=dfst*`var'
}

#delimit ;
* LIST OF Xit;
global dxvarm "dmale dwidowed dnvrmar ddivsep ddeghdeg dhndalev docse dhhsize dnch04 
dnch511 dnch1218 dage dage2 dage3 dnonwhite dlninc
dprof dmantech dskillmn dptskill dunskill darmed dmlninc";
#delimit cr;

gen const=1
eq first: const dfst
* need to install gllamm
gllamm y hprobt_1 $xvarm $dxvarm, i(pid) nrf(1) eqs(first) nip(10) fam(binom) link(probit) adapt trace

*/

log close 









