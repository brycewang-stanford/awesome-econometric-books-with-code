* Regression Analysis of Count Data (2nd ed.), Chapter 10 -- Stata reference
* run of racd10.do. Left out: the bootstrap standard errors of the
* control-function estimators (the default robust standard errors are
* compared), mtreatreg (the simulated-likelihood multinomial treatment model)
* and the tabulations.
clear all
do racd_setup.do
parity_open ch10

use "$racd/racd10data", clear
drop if docvis > 70
drop if private==1 & medicaid==1
global XLISTEXOG medicaid age age2 educyr actlim totchr
psum sec10_5_summ docvis private medicaid age age2 educyr actlim totchr income ssiratio

* 10.5.2 one endogenous regressor
poisson docvis private $XLISTEXOG, vce(robust)
pex sec10_5_poisson
psc sec10_5_poisson_ll e(ll)
nbreg docvis private $XLISTEXOG, vce(robust)
pnz sec10_5_nb2
psc sec10_5_nb2_ll e(ll)

regress private income ssiratio $XLISTEXOG, vce(robust)
pex sec10_5_first
predict pres, residuals
poisson docvis private $XLISTEXOG pres, vce(robust)
pex sec10_5_pcf
nbreg docvis private $XLISTEXOG pres, vce(robust)
pnz sec10_5_nbcf

gmm (docvis - exp({xb:private $XLISTEXOG}+{b0})), ///
  instruments(income ssiratio $XLISTEXOG) onestep vce(robust)
pall sec10_5_gmm_add1
gmm (docvis - exp({xb:private $XLISTEXOG}+{b0})), ///
  instruments(income ssiratio $XLISTEXOG) twostep vce(robust) ///
  conv_ptol(1e-10) conv_vtol(1e-12)
pall sec10_5_gmm_add2
estat overid
psc sec10_5_gmm_add2_j r(J)
gmm ((docvis / exp({xb:private $XLISTEXOG}+{b0})) - 1), ///
  instruments(income ssiratio $XLISTEXOG) onestep vce(robust)
pall sec10_5_gmm_mult1
gmm ((docvis / exp({xb:private $XLISTEXOG}+{b0})) - 1), ///
  instruments(income ssiratio $XLISTEXOG) twostep vce(robust) ///
  conv_ptol(1e-10) conv_vtol(1e-12)
pall sec10_5_gmm_mult2
estat overid
psc sec10_5_gmm_mult2_j r(J)

* Terza two-step (aside, not in the text)
global XLISTEXOG2 age age2 educyr actlim totchr
probit private $XLISTEXOG2 income ssiratio
pex sec10_5_terza_probit
predict hat, xb
nl (docvis = exp({xb: private $XLISTEXOG2}+{b0})*( private*normal({theta}+hat)/normal(hat) ///
   + (1-private)*(1-normal({theta}+hat))/(1-normal(hat)) ))
pall sec10_5_terza_nl

* 10.5.3 two endogenous regressors
regress private income ssiratio $XLISTEXOG2, vce(robust)
predict pres1, residuals
regress medicaid income ssiratio $XLISTEXOG2, vce(robust)
pex sec10_5_first_medicaid
predict pres2, residuals
poisson docvis private medicaid $XLISTEXOG2 pres1 pres2, vce(robust)
pex sec10_5_pcf2
* Analytic derivatives: with Stata's numerical ones the robust standard
* errors of this model are off by up to 5% (age: .0703 against .0669;
* ivpoisson gmm and the analytic gmm both give .0669).
gmm (docvis - exp({xb:private medicaid $XLISTEXOG2}+{b0})), ///
  instruments(income ssiratio $XLISTEXOG2) onestep vce(robust) ///
  deriv(/xb = -exp({xb:}+{b0})) deriv(/b0 = -exp({xb:}+{b0}))
pall sec10_5_gmm2_add
gmm ((docvis / exp({xb:private medicaid $XLISTEXOG2}+{b0})) - 1), ///
  instruments(income ssiratio $XLISTEXOG2) onestep vce(robust) ///
  deriv(/xb = -docvis/exp({xb:}+{b0})) deriv(/b0 = -docvis/exp({xb:}+{b0}))
pall sec10_5_gmm2_mult

parity_close
