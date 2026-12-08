* Chapter 17: sample selection.
clear all
do wcs_setup.do
parity_open ch17

* Example 17.6  Wage offer equation for married women: Heckit
use "$wcs/mroz", clear
reg lwage educ exper expersq
pex ex17_6_ols
heckman lwage educ exper expersq, select(inlf = nwifeinc educ exper expersq age kidslt6 kidsge6) twostep
pex ex17_6_heck, eq(lwage)
pex ex17_6_sel, eq(inlf)
psc ex17_6_lambda e(lambda)
heckman lwage educ exper expersq nwifeinc age kidslt6 kidsge6, ///
    select(inlf = nwifeinc educ exper expersq age kidslt6 kidsge6) twostep mills(lambda)
pex ex17_6_noexcl, eq(lwage)
reg lambda nwifeinc educ exper expersq age kidslt6 kidsge6 if inlf
pex ex17_6_mills

* Example 17.7  Selection and endogenous education
use "$wcs/mroz", clear
probit inlf nwifeinc motheduc fatheduc huseduc exper expersq age kidslt6 kidsge6
pex ex17_7_probit
predict double xb, xb
gen double lambda = normalden(xb)/normal(xb)
ivregress 2sls lwage (educ = nwifeinc motheduc fatheduc huseduc age kidslt6 kidsge6) exper expersq lambda, small
* StatsPAI 1.48.0 lists the endogenous regressors first, as Stata does: no endoglast
pex ex17_7_iv

parity_close
