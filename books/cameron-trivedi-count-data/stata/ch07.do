* Regression Analysis of Count Data (2nd ed.), Chapter 7 -- Stata reference
* run of racd07.do. Left out: the T* and Box-Pierce sums computed by hand,
* countfit and the graphs.
clear all
do racd_setup.do
parity_open ch07

use "$racd/racd07data1strikes", clear
tsset MONTH
psum sec7_3_summ STRIKES OUTPUT
glm STRIKES OUTPUT, family(poisson) vce(robust)
pex sec7_3_hac0
foreach L in 4 8 12 16 {
    glm STRIKES OUTPUT, family(poisson) vce(hac nwest `L')
    pex sec7_3_hac`L'
}
quietly poisson STRIKES OUTPUT, vce(robust)
predict double PREDICTED, n
quietly glm STRIKES MONTH, family(poisson) vce(robust)
scalar Devfitted = e(deviance)
scalar Pearsfitted = e(deviance_p)
quietly glm STRIKES, family(poisson) vce(robust)
psc sec7_3_r2_dev 1 - Devfitted/e(deviance)
psc sec7_3_r2_pears 1 - Pearsfitted/e(deviance_p)
quietly correlate STRIKES PREDICTED
psc sec7_3_rho2 r(rho)^2
quietly poisson STRIKES OUTPUT, vce(robust)
predict double RESIDUAL, score
generate double PEARSON = RESIDUAL/sqrt(PREDICTED)
pacf sec7_3_acf_strikes STRIKES 12
pacf sec7_3_acf_residual RESIDUAL 12
pacf sec7_3_acf_pearson PEARSON 12
regress PEARSON L(1/12).PEARSON, vce(robust)
pex sec7_3_ar12
regress PEARSON OUTPUT L(1/12).PEARSON, vce(robust)
pex sec7_3_ar12_x
quietly poisson STRIKES OUTPUT
forvalues i = 0/10 {
   predict double poissfit`i', pr(`i')
}
pmeans sec7_3_pr_poisson poissfit*
quietly nbreg STRIKES OUTPUT
forvalues i = 0/10 {
   predict double nb2fit`i', pr(`i')
}
pmeans sec7_3_pr_nb2 nb2fit*

* 7.11.1 Dynamic models for strikes
use "$racd/racd07data1strikes", clear
tsset MONTH
generate double ystar = STRIKES
replace ystar = 0.5 if ystar == 0
generate double lnystar = ln(ystar)
generate double ytwostar = STRIKES
replace ytwostar = 1 if STRIKES == 0
generate dy0 = STRIKES == 0
generate double lnytwostar = ln(ytwostar)
poisson STRIKES OUTPUT, vce(robust)
pex sec7_11_zq0
poisson STRIKES OUTPUT L.lnystar, vce(robust)
pex sec7_11_zq1
poisson STRIKES OUTPUT L.lnystar L2.lnystar, vce(robust)
pex sec7_11_zq2
poisson STRIKES OUTPUT L.lnystar L2.lnystar L3.lnystar, vce(robust)
pex sec7_11_zq3
poisson STRIKES OUTPUT L.lnytwostar L.dy0, vce(robust)
pex sec7_11_zq1c
generate yL1 = L.STRIKES
generate yL2 = L2.STRIKES
generate yL3 = L3.STRIKES
nl (STRIKES = exp({beta1}+{beta2}*OUTPUT) ), vce(robust)
pall sec7_11_b0
nl (STRIKES = {rho1}*yL1 + exp({beta1}+{beta2}*OUTPUT) ) if yL1 != ., initial(rho1 0.5) vce(robust)
pall sec7_11_b1
nl (STRIKES = {rho1}*yL1 + {rho2}*yL2 + exp({beta1}+{beta2}*OUTPUT) ) if (yL1 != . & yL2 != .), initial(rho1 0.4 rho2 0.1) vce(robust)
pall sec7_11_b2
* the authors' initial() names rho1 twice; rho1 0.1 rho2 0.1 rho3 0 is what Stata uses
nl (STRIKES = {rho1}*yL1 + {rho2}*yL2 + {rho3}*yL3 + exp({beta1}+{beta2}*OUTPUT) ) if (yL1 != . & yL2 != . & yL3 != .), initial(rho1 0.1 rho2 0.1) vce(robust)
pall sec7_11_b3
nl (STRIKES = (1/(1 + exp(-{gamma1}-{gamma2}*OUTPUT)))*yL1 + ///
  exp({beta1}+{beta2}*OUTPUT) ) if yL1 != ., initial(gamma1 0.1 gamma2 0.1) vce(robust)
pall sec7_11_b1z

* 7.11.2 Stock trades
use "$racd/racd07data2stocktrades", clear
tsset t
pacf sec7_11_trades_acf glt 10
poisson glt, vce(robust)
pex sec7_11_intonly
poisson glt x1 x2 x3 x4, vce(robust)
pex sec7_11_static
test x1 x2 x3 x4
psc sec7_11_static_test r(chi2)
predict double yhatP0, n
generate double pearsP0 = (glt - yhatP0) / sqrt(yhatP0)
poisson glt x1 x2 x3 x4 L.pearsP0, vce(robust)
pex sec7_11_p1
poisson glt x1 x2 x3 x4 L.pearsP0 L2.pearsP0, vce(robust)
pex sec7_11_p2
poisson glt x1 x2 x3 x4 L.pearsP0 L2.pearsP0 L3.pearsP0, vce(robust)
pex sec7_11_p3
generate double gltstar = glt
replace gltstar = 0.5 if gltstar == 0
generate double lngltstar = ln(gltstar)
poisson glt x1 x2 x3 x4 L.lngltstar, vce(robust)
pex sec7_11_trades_zq1
generate one = 1
global XLIST x1 x2 x3 x4
generate gltL1 = L.glt
nl (glt = exp({xb: $XLIST one})), vce(robust)
pall sec7_11_trades_b0
nl (glt = {rho1}*gltL1 + exp({xb: $XLIST one}) ) if gltL1 != ., initial(rho1 0.3) vce(robust)
pall sec7_11_trades_b1

parity_close
