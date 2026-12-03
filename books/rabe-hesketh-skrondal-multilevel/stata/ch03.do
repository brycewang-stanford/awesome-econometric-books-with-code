* Chapter 3 -- Random-intercept models with covariates (smoking and birthweight)
* Reference run for ch03_random_intercept_covariates.py; after the book's ch3.do.
* The book fits mixed with vce(robust); sp.mixed has no sandwich estimator,
* so mixed is run here with model-based standard errors, and so is xtreg, mle
* (sp.panel(method="mle") refuses cluster=; see the script).
do rh_setup
parity_open ch03
use "$ml/smoking", clear
xtset momid
local X smoke male mage hsgrad somecoll collgrad married black kessner2 kessner3 novisit pretri2 pretri3

* 3.4.1 Using xtreg
xtreg birwt `X', mle
pex sec3_4_xtreg_mle
* 3.4.2 Using mixed
mixed birwt `X' || momid:, mle
pex sec3_4_mixed_ml
pvc sec3_4_mixed_ml_vc
estat icc
pnum sec3_4_icc icc r(icc2) se r(se2)
xtreg birwt hsgrad somecoll collgrad married black, mle
pex sec3_5_reduced

* 3.6 Hypothesis tests
mixed birwt `X' || momid:, reml
pex sec3_6_reml
pvc sec3_6_reml_vc
quietly mixed birwt `X' || momid:, mle
testparm kessner2 kessner3
ptest sec3_6_testparm
estimates store full
quietly mixed birwt smoke male mage hsgrad somecoll collgrad married black novisit pretri2 pretri3 || momid:, mle
lrtest full .
pnum sec3_6_lrtest chi2 r(chi2) df r(df) p r(p)

* 3.7 Between and within effects
xtreg birwt `X', be
pex sec3_7_be
xtreg birwt smoke male mage kessner2 kessner3 novisit pretri2 pretri3, fe vce(robust)
pex sec3_7_fe_robust
quietly xtreg birwt `X', fe
estimates store fixed
pex sec3_7_fe
quietly xtreg birwt `X', mle
estimates store ml
hausman fixed ml, equations(1:1)
pnum sec3_7_hausman chi2 r(chi2) df r(df) p r(p)
quietly xtreg birwt `X', re
estimates store gls
hausman fixed gls
pnum sec3_7_hausman_re chi2 r(chi2) df r(df) p r(p)

* 3.7.6 Different within and between effects
egen mn_smok = mean(smoke), by(momid)
generate dev_smok = smoke - mn_smok
xtreg birwt dev_smok mn_smok male mage hsgrad somecoll collgrad married black kessner2 kessner3 novisit pretri2 pretri3, mle
pex sec3_7_within_between
lincom mn_smok - dev_smok
plc sec3_7_lincom
foreach v in male mage kessner2 kessner3 novisit pretri2 pretri3 {
    egen mn_`v' = mean(`v'), by(momid)
}
xtreg birwt smoke male mage hsgrad somecoll collgrad married black kessner2 kessner3 novisit pretri2 pretri3 mn_smok mn_male mn_mage mn_kessner2 mn_kessner3 mn_novisit mn_pretri2 mn_pretri3, mle
pex sec3_7_mundlak
testparm mn_*
ptest sec3_7_mundlak_test

parity_close
