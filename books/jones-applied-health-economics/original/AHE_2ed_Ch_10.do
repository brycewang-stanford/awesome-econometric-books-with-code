version 12

* DISCLAIMER: The following code is provided as is and should be used at your own risk. 
* No user support is available.
*
* Andrew Jones, 2007, last updated 12 November 2012 
*
*
* This program relates to the material described in Chapter 10 of the book 
* Jones, A.M., Rice, N., Bago d'Uva, T. & Balia, S. (2007)
* "Applied Health Economics", London: Routledge {ISBN: 9780415397728}  

* PRELIMINARIES

clear
set trace off
set more off

* Alter the following command to match the folder that you are using:
cd "c:\My Documents\Routledge book\2nd edition\programs\"

capture log close
log using "AHE_2ed_Ch_10.log", replace

use "AHE_2ed_Ch_2.dta" , clear


*--------------------The codes in this section are taken from Chapter 9-------------------*
* SET INDIVIDUAL (i) AND TIME (t) INDEXES
xtset pid wavenum

sort pid wavenum


* CHECK AND RECODE DEPENDENT VARIABLE (HLLT)
summ hllt
tab hllt
gen hprob=hllt
recode hprob -9=.
recode hprob -1=.
recode hprob 2=0
summ hprob

*DEFINE GLOBAL FOR VARIABLE LISTS
#delimit ;
* LIST OF Xit;
global xvars "male widowed nvrmar divsep deghdeg hndalev 
ocse hhsize nch04 nch511 nch1218 age age2 age3 nonwhite
prof mantech skillmn ptskill unskill armed 
lninc";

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

**** Generate wave one time-invariant variables               **** ;
sort pid wavenum 
#delimit ;
foreach X of varlist male widowed nvrmar divsep deghdeg hndalev ocse hhsize nch04 
nch511 nch1218 age age2 age3 nonwhite
selfemp unemp retired matleave famcare student ltsick
prof mantech skillmn ptskill unskill  armed 
lninc hlghq1 hprob { ;
by pid: gen `X't1 = `X'[1] ;
} ;

**** Generate t-1 variables for x-sectional probits           **** ;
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
global xvard "hprobt_1 male widowed nvrmar divsep deghdeg 
hndalev ocse hhsize nch04 nch511 nch1218 age age2 age3 nonwhite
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


*----------------------------------------------------------------------------------------------*


****** ATTRITION  *******
* Tabulate survival rate etc.
gen miss=insampm
replace miss=. if insampm==0
summ insampm miss

program define table 
   { 
     quietly summ miss if wavenum == 1 
     scalar N0 = r(N) 
     forvalues j = 2(1)8 { 
        display "wavenum == "`j' 
        quietly summ miss if (wavenum == `j'-1) 
        scalar N1 = r(N) 
        quietly summ miss if (wavenum == `j' & miss[_n-1] ~= .)  
        scalar N2 = r(N) 
        quietly summ miss if (wavenum == `j' & miss[_n-1] == .) 
        scalar N3 = r(N)         
        quietly summ miss if (wavenum == `j') 
        scalar N4 = r(N) 
        scalar dropout = N1 - N2 
        scalar rejoiner = N3  
        scalar rattr = ((N1 - N2)/N1) 
        scalar nattr = ((N1 - N4)/N1) 
        scalar surv = N4/N0 
        display "No. individuals at wave = " `j'-1 " = " N1 
        display "No. individuals at wave = " `j' " = " N4 
        display "Survival rate = " surv " Drop outs = " dropout " Re-joiner = " rejoiner 
        display "Raw Attrition rate = " rattr "Net Attrition rate = " nattr 
        display "  " 
        } 
} 
end 

table



*-------------------------------------------------------------------------------------------------------

*******Section 10.2: Testing for non-response bias***********

* VERBEEK-NIJMAN TEST FOR ATTRITION IN RE MODELS
gen Tld=insampm[_n+1]

* SIMPLE STATIC MODELS

* i) WITH Ti  
quietly probit y $xvard Ti, robust cluster(pid)
test Ti=0
quietly xtprobit y $xvars Ti, intp(24)
test Ti=0

* ii) WITH ALLWAVESM  
quietly probit y $xvars allwavesm, robust cluster(pid)
test allwavesm=0
quietly xtprobit y $xvars allwavesm, intp(24)
test allwavesm=0

* iii) WITH Sit+1
quietly probit y $xvars nextwavem, robust cluster(pid)
test nextwavem=0
quietly xtprobit y $xvars nextwavem, intp(24)
test nextwavem=0

* DYNAMIC MUNDLAK/WOOLDRIDGE VERSION

* i) WITH Ti  
quietly probit y $xvarw Ti, robust cluster(pid)
test Ti=0
quietly xtprobit y $xvarw Ti, intp(24)
test Ti=0

* ii) WITH ALLWAVESM  
quietly probit y $xvarw allwavesm, robust cluster(pid)
test allwavesm=0
quietly xtprobit y $xvarw allwavesm, intp(24)
test allwavesm=0

* iii) WITH Sit+1
quietly probit y $xvarw nextwavem, robust cluster(pid)
test nextwavem=0
quietly xtprobit y $xvarw nextwavem, intp(24)
test nextwavem=0



*-------------------------------------------------------------------------------------------------------
*******Section 10.3: Estimation ************
**** Generate weights based on probs from wave specific probits **** 

forvalues j = 2(1)8 { 
quietly probit insampm $z1 if (wavenum == `j') 
predict p`j' , p 
predict lc`j', xb
gen imr`j'=normalden(lc`j')/normprob(lc`j')
gen ipw`j' = 1/p`j' 
dprobit insampm $z1 if (wavenum == `j') 
} 

gen imr = 0 
forvalues k = 2(1)8 { 
replace imr = imr`k' if wavenum == `k' 
} 

gen ipw = 1 
forvalues k = 2(1)8 { 
replace ipw = ipw`k' if wavenum == `k' 
} 
drop p2-ipw8 

summ ipw imr

* POOLED REGRESSIONS WITH WOOLDRIDGE (2002) IPW-1
dprobit y $xvarw [pweight=ipw], robust cluster(pid)
probit y $xvarw [pweight=ipw], robust cluster(pid)
quietly probit y $xvarw_f [pweight=ipw], robust cluster(pid)
margins, dydx(*)

#delimit ;
* GLOBAL FOR MUNDLAK-WOOLDRIDGE SPECIFICATION OF ai;
global xvarw "hprobt_1 male widowed nvrmar divsep deghdeg hndalev 
ocse hhsize nch04 nch511 nch1218 age age2 age3 nonwhite lninc 
prof mantech skillmn ptskill unskill 
hprobt1 mlninc";

global xvarw_f "i.hprobt_1 i.male i.widowed i.nvrmar i.divsep i.deghdeg i.hndalev 
i.ocse hhsize nch04 nch511 nch1218 c.age c.age#c.age c.age#c.age#c.age i.nonwhite lninc 
i.prof i.mantech i.skillmn i.ptskill i.unskill 
i.hprobt1 mlninc";
#delimit cr;

dprobit y $xvarw [pweight=ipw] if allwavesm==1, robust cluster(pid)
probit y $xvarw [pweight=ipw] if allwavesm==1, robust cluster(pid)
quietly probit y $xvarw_f [pweight=ipw] if allwavesm==1, robust cluster(pid)
margins, dydx(*)

log close

