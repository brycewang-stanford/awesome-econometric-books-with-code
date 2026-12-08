* Regression Analysis of Count Data (2nd ed.), Chapter 8 -- Stata reference
* run of racd08.do. The copula draws are NumPy's (python ch08_multivariate.py
* writes them to the cache). Left out: nlsur and the bivariate negative
* binomial ml program (no StatsPAI counterpart), and the graphs.
clear all
do racd_setup.do
parity_open ch08

import delimited using "$racd/sim_ch08.csv", clear asdouble
ktau c_y1 c_y2
psc sec8_5_clayton_tau_a r(tau_a)
psc sec8_5_clayton_tau_b r(tau_b)
ktau g_y1 g_y2
psc sec8_5_gumbel_tau_a r(tau_a)
psc sec8_5_gumbel_tau_b r(tau_b)

use "$racd/racd06data1healthcare", clear
psum sec8_9_summ EMR HOSP
quietly correlate EMR HOSP
psc sec8_9_corr r(rho)
quietly correlate EMR HOSP if EMR > 0 & HOSP > 0
psc sec8_9_corr_pos r(rho)
global XLIST EXCLHLTH POORHLTH NUMCHRON ADLDIFF NOREAST MIDWEST WEST AGE ///
  BLACK MALE MARRIED SCHOOL FAMINC EMPLOYED PRIVINS MEDICAID
nbreg EMR $XLIST
predict double mu1, n
scalar alpha1 = e(alpha)
generate double Q1y1 = EMR - mu1
generate double Q2y1 = (EMR-mu1)^2 - (1+2*alpha1*mu1)*(EMR-mu1) - (1+alpha1*mu1)*mu1
nbreg HOSP $XLIST
predict double mu2, n
scalar alpha2 = e(alpha)
generate double Q1y2 = HOSP - mu2
generate double Q2y2 = (HOSP-mu2)^2 - (1+2*alpha2*mu2)*(HOSP-mu2) - (1+alpha2*mu2)*mu2
generate one = 1
foreach t in 11 12 21 22 {
    local a = substr("`t'", 1, 1)
    local b = substr("`t'", 2, 1)
    generate double q`t' = Q`a'y1*Q`b'y2
    quietly regress one q`t', noconstant
    psc sec8_9_test`t' e(N)*e(r2)
}
generate CONSTANT = 1
nl (EMR = exp({xb3: $XLIST CONSTANT})), vce(robust) nolog
pall sec8_9_nls_EMR
nl (HOSP = exp({xb4: $XLIST CONSTANT})), vce(robust) nolog
pall sec8_9_nls_HOSP
poisson EMR $XLIST, vce(robust)
pex sec8_9_poisson_EMR
poisson HOSP $XLIST, vce(robust)
pex sec8_9_poisson_HOSP
nbreg EMR $XLIST, vce(robust)
pex sec8_9_nb2_EMR
nbreg HOSP $XLIST, vce(robust)
pex sec8_9_nb2_HOSP

parity_close
