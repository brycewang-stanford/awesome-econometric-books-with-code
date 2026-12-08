* ---- 7.3 Two Stage Least Squares
* wald_2sls.do

clear
capture log close

use https://raw.github.com/scunning1975/mixtape/master/card.dta, clear

* Calculate the Wald estimator manually as the ratio fo two covariances, then 2SLS, then appropriate tests on weak instrument first stage.

* 1. Wald IV as a ratio of two covariances: Cov(lwage,nearc4)/Cov(educ,nearc4)
* Cov(Y,Z) = E[YZ] - E[Y]E[Z]
* Cov(S,Z) = E[SZ] - E[S]E[Z]

egen mean_wage = mean(lwage)
egen mean_iv = mean(nearc4)
egen mean_educ = mean(educ)
gen yz_product = mean_wage*mean_iv
gen sz_product = mean_educ*mean_iv

gen yz = lwage*nearc4
gen sz = educ*nearc4

egen mean_yz = mean(yz)
egen mean_sz = mean(sz)

* Wald estimator: Cov(Y,Z) / Cov(S,Z)
gen cov_yz = mean_yz - yz_product
gen cov_sz = mean_sz - sz_product

gen wald_iv1 = cov_yz/cov_sz 


* 2. Wald IV as a ratio of two OLS regression coefficients
regress lwage nearc4, robust
gen rf = _b[nearc4] 

regress educ nearc4, robust
gen fs = _b[nearc4] 

gen wald_iv2 = rf/fs
su wald_iv2


* 3. Wald IV as Twostage least squares
regress educ  nearc4, robust
predict shat

regress lwage  shat, robust
gen wald_2sls1 = _b[shat]


* 4. Wald IV as Twostage least squares
ivregress 2sls lwage (educ=nearc4), first robust
gen wald_2sls2 = _b[educ]

su wald*

* ---- 7.6 College in the County Exercise
* weakiv.do.  

clear
capture log close

use https://raw.github.com/scunning1975/mixtape/master/card.dta, clear

ivregress 2sls lwage (educ=nearc4), first robust

weakivtest // Olea-Pflueger effective F statistic
twostepweakiv 2sls lwage (educ = nearc4), robust // Anderson-Rubin confidence intervals

* ---- Judge Fixed Effects
use https://github.com/scunning1975/mixtape/raw/master/judge_fe.dta, clear
 
global judge_pre judge_pre_1 judge_pre_2 judge_pre_3 judge_pre_4 judge_pre_5 judge_pre_6 judge_pre_7 judge_pre_8
global demo black age male white 
global off      fel mis sum F1 F2 F3 F M1 M2 M3 M 
global prior priorCases priorWI5 prior_felChar  prior_guilt onePrior threePriors
global control2     day day2 day3  bailDate t1 t2 t3 t4 t5 t6


* Naive OLS
* minimum controls
reg guilt jail3 $control2, robust
* maximum controls
reg guilt jail3 possess robbery DUI1st drugSell aggAss $demo $prior $off  $control2 , robust


** Instrumental variables estimation
* 2sls main results
* minimum controls
ivregress 2sls guilt (jail3= $judge_pre) $control2, robust
* maximum controls
ivregress 2sls guilt (jail3= $judge_pre) possess robbery DUI1st drugSell aggAss $demo $prior $off $control2 , robust

* JIVE main results
* minimum controls
jive guilt (jail3= $judge_pre) $control2, robust
* maximum controls
jive guilt (jail3= $judge_pre) possess robbery DUI1st drugSell aggAss $demo $prior $off $control2 , robust

* ---- Elasticity of Demand
* fish.do. Estimate a simple 2SLS model using storms as an instrument for price

* ssc install ivreg2
* ssc install weakivtest
* ssc install twostepweakiv
* ssc install moremata

*-> Fulton Fish Market `Stormy' instrument
use "https://github.com/scunning1975/mixtape/raw/master/Fulton.dta", clear

label variable q "Log quantity of whiting sold in pounds"
label variable p "Log average daily price per pound"

reg q p i.Mon i.Tue i.Wed i.Thu, robust
ivregress 2sls q i.Mon i.Tue i.Wed i.Thu (p = Stormy), robust first
weakivtest
twostepweakiv 2sls q (p = Stormy ) i.Mon i.Tue i.Wed i.Thu, robust
