* Regression Analysis of Count Data (2nd ed.), Chapter 3 -- Stata reference
* run of racd03.do. Left out: the bootstraps, countfit, the ml programs that repeat
* poisson / nbreg, and the graphs. The simulated data of 3.3.6 are NumPy's
* draws (python ch03_poisson_negbin.py writes them to the cache).
clear all
do racd_setup.do
parity_open ch03

use "$racd/racd03data", clear
global XLIST SEX AGE AGESQ INCOME LEVYPLUS FREEPOOR FREEREPA ILLNESS ///
   ACTDAYS HSCORE CHCOND1 CHCOND2
psum sec3_2_summ DVISITS $XLIST

* 3.2 Poisson with various standard errors
poisson DVISITS $XLIST, vce(robust)
pex sec3_2_poisson_rob
glm DVISITS $XLIST, family(poisson) link(log) vce(robust)
pex sec3_2_glm_rob
poisson DVISITS $XLIST
pex sec3_2_poisson
glm DVISITS $XLIST, family(poisson) link(log)
pex sec3_2_glm
glm DVISITS $XLIST, family(poisson) link(log) scale(x2)
pex sec3_2_glm_x2
poisson DVISITS $XLIST, vce(opg)
pex sec3_2_poisson_opg
glm DVISITS $XLIST, family(poisson) link(log) vce(opg)
pex sec3_2_glm_opg
* Poisson with NB2 standard errors
quietly poisson DVISITS $XLIST
matrix InvHessian = e(V)
matrix b = e(b)
scalar Nobs = e(N)
scalar k = e(k)
predict double mu, n
generate double terminsum = ((DVISITS - mu)^2 - mu) / (mu^2)
quietly summarize terminsum
scalar alphanb2 = r(sum) / (Nobs-k)
psc sec3_2_alphanb2 alphanb2
generate double NB2weight = mu + alphanb2*mu^2
matrix accum Vmiddle = $XLIST [pweight = NB2weight]
matrix VNB2 = InvHessian*Vmiddle*InvHessian
ereturn post b VNB2, obs(5190)
pex sec3_2_poisson_nb2se

* 3.3 NB2 and NB1
nbreg DVISITS $XLIST, dispersion(mean)
pnz sec3_3_nb2
scalar llnb2 = e(ll)
nbreg DVISITS $XLIST, dispersion(mean) vce(robust)
pnz sec3_3_nb2_rob
nbreg DVISITS $XLIST, dispersion(constant)
pnz sec3_3_nb1
scalar llnb1 = e(ll)
nbreg DVISITS $XLIST, dispersion(constant) vce(robust)
pnz sec3_3_nb1_rob
nbreg DVISITS $XLIST, dispersion(mean) vce(opg)
pnz sec3_3_nb2_opg
* NB2 QGPMLE: glm with alpha fixed at the Poisson moment estimate
glm DVISITS $XLIST, family(nbinomial `=alphanb2')
pex sec3_3_qgpmle
glm DVISITS $XLIST, family(nbinomial `=alphanb2') vce(robust)
pex sec3_3_qgpmle_rob
* NB2 QGPMLE as GMM (the authors' {b2} on both AGE and AGESQ is kept)
gmm ( (DVISITS - exp({b1}*SEX+{b2}*AGE+{b2}*AGESQ+{b3}*INCOME+{b4}*LEVYPLUS ///
      +{b5}*FREEPOOR+{b6}*FREEREPA+{b7}*ILLNESS+{b8}*ACTDAYS+{b9}*HSCORE    ///
      +{b10}*CHCOND1+{b11}*CHCOND2+{b0}))                                   ///
      / (1 + alphanb2*exp({b1}*SEX+{b2}*AGE+{b2}*AGESQ+{b3}*INCOME+{b4}*LEVYPLUS ///
      +{b5}*FREEPOOR+{b6}*FREEREPA+{b7}*ILLNESS+{b8}*ACTDAYS+{b9}*HSCORE    ///
      +{b10}*CHCOND1+{b11}*CHCOND2+{b0})) ), instruments($XLIST) onestep
pall sec3_3_qgpmle_gmm

* 3.4 Overdispersion tests
quietly summarize DVISITS
psc sec3_4_varmean r(Var)/r(mean)
quietly poisson DVISITS $XLIST
scalar llpoisson = e(ll)
psc sec3_4_lr_nb2 2*(llnb2 - llpoisson)
psc sec3_4_lr_nb1 2*(llnb1 - llpoisson)
generate double ystar = ((DVISITS - mu)^2 - DVISITS) / mu
regress ystar mu, noconstant
pex sec3_4_lm_nb2
regress ystar mu, noconstant vce(robust)
pex sec3_4_lm_nb2_rob
regress ystar
pex sec3_4_lm_nb1
regress ystar, vce(robust)
pex sec3_4_lm_nb1_rob

* 3.6 Marginal effects
regress DVISITS $XLIST, vce(robust)
pex sec3_6_ols
poisson DVISITS $XLIST, vce(robust)
margins, dydx(*)
pmg sec3_6_ame
quietly poisson DVISITS $XLIST, vce(robust)
margins, dydx(*) atmeans
pmg sec3_6_mem
quietly poisson DVISITS $XLIST, vce(robust)
margins, eyex(*)
pmg sec3_6_eyex
poisson DVISITS i.SEX c.AGE##c.AGE c.INCOME i.LEVYPLUS i.FREEPOOR i.FREEREPA ///
  c.ILLNESS c.ACTDAYS c.HSCORE i.CHCOND1 i.CHCOND2, vce(robust)
margins, dydx(*)
pmg sec3_6_ame_fv
quietly poisson DVISITS i.SEX c.AGE##c.AGE c.INCOME i.LEVYPLUS i.FREEPOOR i.FREEREPA ///
  c.ILLNESS c.ACTDAYS c.HSCORE i.CHCOND1 i.CHCOND2, vce(robust)
margins, dydx(*) atmeans
pmg sec3_6_mem_fv
quietly poisson DVISITS $XLIST, vce(robust)
foreach v of global XLIST {
    quietly summarize `v'
    file write pfile "sec3_6_ssc,`v'," %21.0g (_b[`v']*r(sd)) ",0" _n
}

* 3.7 Other models
use "$racd/racd03data", clear
cloglog DVISITS $XLIST, vce(robust)
pex sec3_7_cloglog
probit DVISITS $XLIST, vce(robust)
pex sec3_7_probit
logit DVISITS $XLIST, vce(robust)
pex sec3_7_logit
generate DVISITS8ormore = DVISITS
replace DVISITS8ormore = 8 if DVISITS > 8
oprobit DVISITS8ormore $XLIST, vce(robust)
pnz sec3_7_oprobit
matrix b = e(b)
quietly regress DVISITS $XLIST
local j = 0
foreach v of global XLIST {
    local ++j
    file write pfile "sec3_7_oprobit_rescaled,`v'," %21.0g (e(rmse)*b[1,`j']) ",0" _n
}
regress DVISITS $XLIST, vce(robust)
pex sec3_7_ols_y
generate double LNDVISITS = ln(DVISITS + 0.1)
regress LNDVISITS $XLIST, vce(robust)
pex sec3_7_ols_lny
generate double SQRTDVISITS = sqrt(DVISITS)
regress SQRTDVISITS $XLIST, vce(robust)
pex sec3_7_ols_sqrty
generate one = 1
nl (DVISITS = exp({xb: $XLIST one})), vce(robust)
pall sec3_7_nls

* 3.3.6 Simulation (NumPy draws)
import delimited using "$racd/sim_ch03.csv", clear asdouble
poisson yp x, vce(robust)
pex sec3_3_sim_p_yP
poisson ynb1 x, vce(robust)
pex sec3_3_sim_p_yNB1
poisson ynb2 x, vce(robust)
pex sec3_3_sim_p_yNB2
foreach y in NB1 NB2 {
    local v = lower("y`y'")
    nbreg `v' x
    pnz sec3_3_sim_nb2def_y`y'
    nbreg `v' x, vce(robust)
    pnz sec3_3_sim_nb2rob_y`y'
    nbreg `v' x, dispersion(constant)
    pnz sec3_3_sim_nb1def_y`y'
    nbreg `v' x, dispersion(constant) vce(robust)
    pnz sec3_3_sim_nb1rob_y`y'
}

parity_close
