* Cameron and Trivedi, Chapter 6.5.4 -- nonlinear 2SLS: y = x^2 + u with an
* endogenous x (mma06p2twostage.do; the LIMDEP program mma06p1nl2sls.lim
* generated the data).
clear all
do mma_setup.do
parity_open ch06

infile y x xsq z zsq u v using "$mma/mma06p1nl2sls.asc", clear
summarize
* Table 6.4: OLS is inconsistent
regress y xsq, noconstant
pex ex6_4_ols
regress y xsq, noconstant robust
pex ex6_4_ols_robust
* the "wrong" two-stage estimator: fitted x, then squared
regress x z, noconstant
predict xhat
gen xhatsq = xhat*xhat
regress y xhatsq, noconstant
pex ex6_4_twostage_wrong
* NL2SLS: regress xsq on the instrument, then y on the fitted xsq ...
regress xsq z, noconstant
predict xsqhat
regress y xsqhat, noconstant
pex ex6_4_nl2sls_byhand
* ... which is IV with instrument z
ivregress 2sls y (xsq = z), noconstant small
pex ex6_4_nl2sls

parity_close
