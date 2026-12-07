*------------------------------------------------------------------------------------------*

* DISCLAIMER: The following code is provided as is and should be used at your own risk.    * 
* No user support is available.                                                            *

* Teresa Bago d'Uva, February 2012


* This program relates to the material described in Chapter 11 of the book 
* Jones, A.M., Rice, N., Bago d'Uva, T. & Balia, S. (2012)
* "Applied Health Economics", London: Routledge   


* To run this do-file (main file) in Stata the user must:                                  *
* 1) Install the user-written commands fmm and hnblogit using "ssc install" and the        *
*    command countfit using findit countfit and following the links                        *
* 2) Store the ancillary do-files "lcnb_pan do file" & "lchurdle_pan do file" in the same  *
*    directory as the main file                                                            *   



/* DATASET CONTAINS PORTUGUESE DATA TAKEN FROM THE EUROPEAN COMMUNITY HOUSEHOLD PANEL        
wave - identifies wave to which each observation corresponds: 2,..., 5 (years 1995 to 1998)
pidc - individual identifier
visitspec - number of visits to a specialist in the previous 12 months
age
male
lhincome - log(household income deflated by PPPs and national CPIs and divided by the OECD
           modified equivalence scale)
lsahbad  - dummy variable that equals one if one year lagged self-assessed general health 
           status is bad or very bad                                                      */

*------------------------------------------------------------------------------------------*
* Section 11.1 DATA                                                                        *
*------------------------------------------------------------------------------------------*

* Alter the following command to match the folder that you are using:
cd "c:\My Documents\Routledge book\2nd edition\programs\"

capture log close
log using "AHE_2ed_Ch11.log", replace


* Load dataset                                                                             *
clear
use "AHE_2ed_Ch_11.dta", clear

* Define dependent variable and create list of covariates for estimation                   *
rename visitspe y
global xvar "age male lhincome lsahbad" 


*------------------------------------------------------------------------------------------*
* Section 11.2 POISSON REGRESSION                                                          *
*------------------------------------------------------------------------------------------*

*** Estimate model                                                                       ***
poisson y $xvar

*** Obtain marginal effects                                                              ***
qui poisson y age i.male lhincome i.lsahbad
margins, dydx(*)

* Pseudo-ML - robust standard errors                                                       *
poisson y $xvar, robust




*------------------------------------------------------------------------------------------*
* Section 11.3 - NEGATIVE BINOMIAL MODEL                                                   *
*------------------------------------------------------------------------------------------*

*** Estimate model                                                                       ***
nbreg y $xvar

* Save results for later
estimates store nb

*** Obtain marginal effects                                                              ***
qui nbreg y age i.male lhincome i.lsahbad
margins, dydx(*)

*** Estimate Generalised Negative Binomial and save results for later                    ***
gnbreg y $xvar, lna($xvar) 
estimates store gnb



*------------------------------------------------------------------------------------------*
* Section 11.4: ZERO-INFLATED MODELS                                                       *
*------------------------------------------------------------------------------------------*


*** Estimate ZIP model with constant zero-inflation probability                          ***
zip y $xvar, inflate(_cons) vuong

*** Obtain marginal effects                                                              ***
qui zip y age i.male lhincome i.lsahbad, inflate(_cons) vuong
margins, dydx(*)


*** Estimate ZIP model with variable zero-inflation probability                          ***
zip y $xvar, inflate($xvar)

*** Estimate ZINB with variable zero-inflation probability and save results              ***
zinb y $xvar, inflate($xvar) vuong zip
estimates store zinb

*** Obtain marginal effects                                                              ***
qui zinb y age i.male lhincome i.lsahbad, inflate(age i.male lhincome i.lsahbad)
margins, dydx(*)




*------------------------------------------------------------------------------------------*
* Section 11.5 HURDLE MODELS                                                               *
*------------------------------------------------------------------------------------------*

*** Estimate model                                                                       ***
hnblogit y $xvar 
estimates store hnb



*** Obtain marginal effects                                                              ***

* The command hnblogit is not supported by margins but is supported by the                 *
* commands logit and ztnb (zero-truncated NB) which estimate the two parts                 *
* of the hurdle models separately                                                          *
* part 1
qui logit y age i.male lhincome i.lsahbad
margins, dydx(*)

* part 2
qui ztnb y age i.male lhincome i.lsahbad if y>0
margins, dydx(*) predict(cm)




*------------------------------------------------------------------------------------------*
* Section 11.6: FINITE MIXTURE/LATENT CLASS MODELS                                         *
*------------------------------------------------------------------------------------------*

*** Estimate model and save results                                                      ***
fmm y $xvar, components(2) mixtureof(negbin2) technique(bfgs)
estimates store lcnb


*** Obtain fitted values for each latent class                                           ***
predict y_c1, eq(component1) 
predict y_c2, eq(component2) 
* Sample means
summ y_c1 y_c2
drop y_c1 y_c2


*** Tests of equality of coefficients across classes                                     ***
test [component1=component2]
test [component1]lhincome = [component2]lhincome
test [component1]lsahbad = [component2]lsahbad
test [component1]male = [component2]male
test [component1]age = [component2]age




*** Obtain marginal effects                                                              ***

* The fmm model is supported by the margins command but does not allow                     *
* for factor variables. We obtain average marginal effects for                             *
* continuous variables for each latent class, and overall                                  *
margins, dydx(age lhincome) predict(eq(component1))
margins, dydx(age lhincome) predict(eq(component2))
margins, dydx(age lhincome) 


* Obtain incremental effects for a binary variable                                         *
preserve
replace male = 1
predict e_male1_1,  eq(component1)
predict e_male1_2,  eq(component2)
predict e_male1
replace male = 0
predict e_male0_1,  eq(component1)
predict e_male0_2,  eq(component2)
predict e_male0
gen ae_fmm_1 = e_male1_1-e_male0_1
gen ae_fmm_2 = e_male1_2-e_male0_2
gen ae_fmm = e_male1-e_male0
summ ae_fmm_1 ae_fmm_2 ae_fmm
restore


 
*** Display information criteria for alternative cross-sectional models                  ***
estimates stats nb gnb zinb hnb lcnb
drop _est_*


* Further comparison of quality of fit of models supported by countfit command             *
countfit y $xvar, prm nbreg zinb noestimates nofit 
drop PRM* NBRM* ZINB*

*------------------------------------------------------------------------------------------*
* Section 11.7: FINITE MIXTURE/LATENT CLASS MODELS FOR PANEL DATA                          *
*------------------------------------------------------------------------------------------*


* Recode wave to 1-4 so that remaining code is valid for panels with waves coded as 1-4    *
replace wave=wave-1

* Convert data file to wide form (handy for definition of programs for estimation of       *
* Latent Class models (LCM) for panel data                                                 *
reshape wide y $xvar , i(pidc) j(wave) 


* Create lists of variables to be used in estimation panel LCM                             * 
global xvar1 "age1 male1 lhincome1 lsahbad1" 
global xvar2 "age2 male2 lhincome2 lsahbad2" 
global xvar3 "age3 male3 lhincome3 lsahbad3" 
global xvar4 "age4 male4 lhincome4 lsahbad4" 


/* Latent Class Negative Binomial Model for Panel Data */

* Call program that defines log-likelihood of panel LCM with two latent classes and NB2    *
* for each class                                                                           *
run "lcnb_pan do file"

* Define constraints inherent to model                                                     * 
const drop _all
global i=1
foreach wave in 2 3 4 {
		foreach var in $xvar {
			const $i [xb1]`var'1=[xb1_w`wave']`var'`wave'
			global i=$i+1
			const $i [xb2]`var'1=[xb2_w`wave']`var'`wave'
			global i=$i+1
		}
		const $i [xb1]_cons=[xb1_w`wave']_cons
		global i=$i+1
		const $i [xb2]_cons=[xb2_w`wave']_cons
		global i=$i+1
		const $i [alfa1]_cons=[alfa1_w`wave']_cons
		global i=$i+1
		const $i [alfa2]_cons=[alfa2_w`wave']_cons
		global i=$i+1
}
global i=$i-1


*** Define starting values for estimation of panel LCNB (with constant pi) from          ***
*** estimates of pooled NB                                                               ***
estimates restore nb
mat bnb = e(b)

* Initial values for NB within each class                                                  *
scalar dif_init=.2
mat initc1=(bnb[1,1..e(k)-2],(1+dif_init)*bnb[1,e(k)-1],e(alpha))
mat initc2=(bnb[1,1..e(k)-2],(1-dif_init)*bnb[1,e(k)-1],e(alpha))

* Initial value for log(pi/(1-pi)), corresponding to pi = 0.5                              *
scalar initpi=0

* Full vector of initial values                                                            *
mat initlcpan=(initc1,initc2, initpi,initc1,initc1,initc1, initc2,initc2,initc2) 

*** Estimate model                                                                       ***
ml model lf lcnb_pan (xb1: $xvar1)       (alfa1:)       (xb2: $xvar1)      (alfa2:) (pi:)                    ///
					 (xb1_w2: $xvar2) (alfa1_w2:) (xb1_w3: $xvar3) (alfa1_w3:) (xb1_w4: $xvar4) (alfa1_w4:)  ///
					 (xb2_w2: $xvar2) (alfa2_w2:) (xb2_w3: $xvar3) (alfa2_w3:) (xb2_w4: $xvar4) (alfa2_w4:), technique(bfgs) const(1-$i)
ml init initlcpan, skip copy
ml maximize, nooutput
ml display, neq(5) diparm(pi,invlogit p)


*** Obtain fitted values for each latent class                                           ***
* Linear indices for each latent class and each wave                                       *
predict xb1_1, eq(xb1) 
predict xb2_1, eq(xb2) 
foreach wave in 2 3 4  {
	predict xb1_`wave', eq(xb1_w`wave') 
	predict xb2_`wave', eq(xb2_w`wave') 
}

* Reshape back to long form to compute fitted values across waves                          *
reshape long y $xvar xb1_ xb2_ , i(pidc) j(wave) 

* Obtain and display summary statistics of fitted E[Y] across waves conditional on each    *
* latent class                                                                             *
gen y_c1=exp(xb1_)
gen y_c2=exp(xb2_)
summ y_c1 y_c2
drop xb1_ xb2_ y_c1 y_c2

*** Tests of equality of coefficients across classes  ***
test  [xb1=xb2]
test  [xb1]lhincome1 = [xb2]lhincome1
test  [xb1]lsahbad1 = [xb2]lsahbad1
test  [xb1]male1 = [xb2]male1
test  [xb1]age1 = [xb2]age1


*** Display information criteria ***
estimates store lcnb_pan
estimates stats nb lcnb lcnb_pan, n(8041)
drop _est_*


/* Latent Class Hurdle Model for Panel Data                                               */


* Call program that defines log-likelihood of panel LCM with two latent classes and hurdle *
* for each class                                                                           *
run "lchurdle_pan do file"


* Define constraints inherent to model                                                     *
const drop _all
global i=1
foreach wave in 2 3 4  {
	foreach part in prob trunc {
		foreach var in $xvar {
			const $i [xb1_`part']`var'1=[xb1_`part'_w`wave']`var'`wave'
			global i=$i+1
			const $i [xb2_`part']`var'1=[xb2_`part'_w`wave']`var'`wave'
			global i=$i+1
		}
		const $i [xb1_`part']_cons=[xb1_`part'_w`wave']_cons
		global i=$i+1
		const $i [xb2_`part']_cons=[xb2_`part'_w`wave']_cons
		global i=$i+1
	}
	const $i [alfa1]_cons=[alfa1_w`wave']_cons
	global i=$i+1
	const $i [alfa2]_cons=[alfa2_w`wave']_cons
	global i=$i+1
}
global i=$i-1


* Reshape back to wide form to estimate model                                              *
reshape wide y $xvar , i(pidc) j(wave) 


*** Define starting values for estimation of panel LC hurdle (with constant pi) from     ***
*** estimates of pooled hurdle                                                           ***
estimates restore hnb
mat bhnb = e(b)
matrix blogit_slopes = bhnb[1,1..(e(k)-3)/2]
matrix blogit_c = [logit]_cons
matrix btrunc_slopes = bhnb[1,(e(k)+1)/2..e(k)-2]
matrix btrunc_c = [negbinomial]_cons
matrix btrunc_a = exp([lnalpha]_cons)

* Save number of parameters of hurdle for later                                            *
scalar k_hurdle = e(k)

* Initial values for each part of hurdle within each class                                 *
scalar dif_init=.2
mat initc1_prob =(blogit_slopes,(1+ dif_init)*blogit_c)
mat initc2_prob =(blogit_slopes,(1- dif_init)*blogit_c)
mat initc1_trunc=(btrunc_slopes,(1+ dif_init)*btrunc_c,btrunc_a)
mat initc2_trunc=(btrunc_slopes,(1- dif_init)*btrunc_c,btrunc_a)

* Initial value for log(pi/(1-pi)), corresponding to pi = 0.5                              * 
mat initpi=0

* Full vector of initial values                                                            *
mat initlchurdle=(	initc1_prob, initc1_trunc,                ///
					initc2_prob,	initc2_trunc,             ///  
					initpi,                                   ///  
					initc1_prob,initc1_prob,initc1_prob,      /// 
					initc2_prob,initc2_prob, initc2_prob,     ///
					initc1_trunc,initc1_trunc,initc1_trunc,   ///
					initc2_trunc,initc2_trunc,initc2_trunc)


*** Estimate model                                                                       ***
ml model lf lchurdle_pan (xb1_prob: $xvar1) (xb1_trunc: $xvar1) (alfa1:)                                                           ///
						 (xb2_prob: $xvar1) (xb2_trunc: $xvar1) (alfa2:)                                                           ///
						 (pi:)                                                                                                     ///
						 (xb1_prob_w2: $xvar2) (xb1_prob_w3: $xvar3) (xb1_prob_w4: $xvar4)                                         ///
						 (xb2_prob_w2: $xvar2) (xb2_prob_w3: $xvar3) (xb2_prob_w4: $xvar4)                                         ///
						 (xb1_trunc_w2: $xvar2) (alfa1_w2:)	(xb1_trunc_w3: $xvar3) (alfa1_w3:) 	(xb1_trunc_w4: $xvar4) (alfa1_w4:) ///
						 (xb2_trunc_w2: $xvar2) (alfa2_w2:)	(xb2_trunc_w3: $xvar3) (alfa2_w3:)  (xb2_trunc_w4: $xvar4) (alfa2_w4:)    , technique(bfgs)  const(1-$i)
ml init initlchurdle, skip copy
ml maximize, nooutput
ml display, neq(6) diparm(pi,invlogit p)
estimates store lchurdle_pan


*** Display information criteria for two panel LCMs and hurdle                           ***
estimates stats lcnb_pan hnb lchurdle_pan, n(8041)
drop _est_*


*** Prepare data for estimation of panel LC hurdle (with variable pi)                    ***
foreach var in $xvar {
	egen mean`var'=rmean( `var'1 `var'2 `var'3 `var'4)
}
global xvarmean "meanage meanmale meanlhincome meanlsahbad" 


*** Define starting values for estimation of panel LC hurdle with variable pi from       ***
*** estimates of panel LC hurdle with constant pi                                        ***
estimates restore lchurdle_pan
mat blchurdle = e(b)

* Initial values for log(pi/(1-pi))                                                        *
scalar initpi0=[pi]_cons
mat initpi_slopes=blogit_slopes-blogit_slopes
mat initpi=(initpi_slopes,initpi0)


* Full vector of initial values                                                            *
mat initlchurdle=	(	blchurdle[1,1..k_hurdle*2],                       ///
						initpi,                                           ///
						blchurdle[1,k_hurdle*2+2..colsof(blchurdle)]	)

*** Estimate model                                                                       ***
ml model lf lchurdle_pan	(xb1_prob: $xvar1) (xb1_trunc: $xvar1) (alfa1:)                                                              ///
							(xb2_prob: $xvar1) (xb2_trunc: $xvar1) (alfa2:)                                                              ///
							(pi:$xvarmean)                                                                                               ///
							(xb1_prob_w2: $xvar2) (xb1_prob_w3: $xvar3)	(xb1_prob_w4: $xvar4)                                            ///
							(xb2_prob_w2: $xvar2) (xb2_prob_w3: $xvar3) (xb2_prob_w4: $xvar4)                                            ///
							(xb1_trunc_w2: $xvar2) (alfa1_w2:)	(xb1_trunc_w3: $xvar3) (alfa1_w3:) 	(xb1_trunc_w4: $xvar4) (alfa1_w4:)   ///
							(xb2_trunc_w2: $xvar2) (alfa2_w2:)	(xb2_trunc_w3: $xvar3) (alfa2_w3:)  (xb2_trunc_w4: $xvar4) (alfa2_w4:), technique(bfgs)  const(1-$i)
ml init initlchurdle, skip copy
ml maximize, nooutput
ml display, neq(7)


* Compute mean probability of belonging to class 1                                         *
predict xbpi, eq(pi) 
gen pi=exp(xbpi)/(1+exp(xbpi))
summ pi
drop xbpi pi


*** Obtain fitted values for each latent class                                           ***

* Linear indices for each latent class, part and wave                                      *
foreach part in prob trunc {
	predict xb1`part'_1, eq(xb1_`part') 
	predict xb2`part'_1, eq(xb2_`part') 
	foreach wave in 2 3 4  {
		predict xb1`part'_`wave', eq(xb1_`part'_w`wave') 
		predict xb2`part'_`wave', eq(xb2_`part'_w`wave') 
	}
}

* Reshape back to long form to compute fitted values across waves                          *
reshape long y $xvar xb1prob_ xb2prob_ xb1trunc_ xb2trunc_ , i(pidc) j(wave) 


* Obtain and display summary statistics of fitted values across waves conditional on each  *
* latent class                                                                             *
* Prob[Y>0]
gen prob_c1=exp(xb1prob_)/(1+exp(xb1prob_))
gen prob_c2=exp(xb2prob_)/(1+exp(xb2prob_))
drop xb1prob_ xb2prob_
* E[Y|Y>0]
predict a1, eq(alfa1)
predict a2, eq(alfa2)
gen pos_c1=exp(xb1trunc_)/(1-exp(-1/a1*log( a1*exp(xb1trunc_)+1)))
gen pos_c2=exp(xb2trunc_)/(1-exp(-1/a2*log( a2*exp(xb2trunc_)+1)))
drop xb1trunc_ xb2trunc_ a1 a2
* E[Y|Y>0]= Prob[Y>0]*E[Y|Y>0]
gen y_c1=prob_c1*pos_c1
gen y_c2=prob_c2*pos_c2

* Summary statistics                         
summ prob_c1 pos_c1 y_c1 prob_c2  pos_c2 y_c2
drop prob_c1 pos_c1 y_c1 prob_c2  pos_c2 y_c2



*** Tests of equality of coefficients across classes                                     ***
test [xb1_prob=xb2_prob]
test [xb1_trunc=xb2_trunc]

test  [xb1_prob]lhincome1 = [xb2_prob]lhincome1
test  [xb1_trunc]lhincome1 = [xb2_trunc]lhincome1
test  [xb1_prob]lsahbad1 = [xb2_prob]lsahbad1
test  [xb1_trunc]lsahbad1 = [xb2_trunc]lsahbad1
test  [xb1_prob]male1 = [xb2_prob]male1
test  [xb1_trunc]male1 = [xb2_trunc]male1
test  [xb1_prob]age1 = [xb2_prob]age1
test  [xb1_trunc]age1 = [xb2_trunc]age1


*** Display information criteria for all panel LCMs                                      ***
estimates store lchurdle_pan_varpi
estimates stats lcnb_pan lchurdle_pan lchurdle_pan_varpi
drop _est_*
