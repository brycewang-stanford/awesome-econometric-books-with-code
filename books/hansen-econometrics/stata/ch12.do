* Hansen, Econometrics, Chapter 12: instrumental variables -- Stata reference
* run of chapter12.do (Tables 12.1-12.3, Card, AJR and Angrist-Krueger).
* Bootstrap standard errors are not exported.
clear all
do hansen_setup.do
parity_open ch12

use "$h/Card1995", clear
gen exp = age76 - ed76 - 6
gen exp2 = (exp^2)/100
gen age2 = (age^2)/100
drop if lwage76 == .

* Table 12.1
reg lwage76 ed76 exp exp2 black reg76r smsa76r, r
pex sec12_11_ols
ivregress 2sls lwage76 exp exp2 black reg76r smsa76r (ed76 = nearc4), r
endoglast
pex sec12_11_iv1
ivregress 2sls lwage76 black reg76r smsa76r (ed76 exp exp2 = nearc4 age76 age2), r perfect
endoglast
pex sec12_11_iv3
ivregress 2sls lwage76 exp exp2 black reg76r smsa76r (ed76 = nearc4a nearc4b), r
endoglast
pex sec12_11_iv2
qui ivregress 2sls lwage76 exp exp2 black reg76r smsa76r (ed76 = nearc4a nearc4b), r
estat overid, forcenonrobust
psc sec12_31_sargan2 r(sargan)
psc sec12_31_score2 r(score)
ivregress 2sls lwage76 black reg76r smsa76r (ed76 exp exp2 = nearc4a nearc4b age76 age2), r perfect
endoglast
pex sec12_11_iv4
qui ivregress 2sls lwage76 black reg76r smsa76r (ed76 exp exp2 = nearc4a nearc4b age76 age2), r perfect
estat overid, forcenonrobust
psc sec12_31_sargan4 r(sargan)
ivregress liml lwage76 exp exp2 black reg76r smsa76r (ed76 = nearc4a nearc4b), r
endoglast
pex sec12_11_liml
qui ivregress liml lwage76 exp exp2 black reg76r smsa76r (ed76 = nearc4a nearc4b), r
estat overid, forcenonrobust
psc sec12_31_liml_ar r(ar)

* Table 12.2: first stage
reg lwage76 exp exp2 black reg76r smsa76r nearc4, r
pex sec12_12_rf
reg ed76 exp exp2 black reg76r smsa76r nearc4, r
pex sec12_12_fs1
testparm nearc4
psc sec12_12_F1 r(F)
reg ed76 black reg76r smsa76r nearc4 age76 age2, r
pex sec12_12_fs2
testparm nearc4 age76 age2
psc sec12_12_F2 r(F)
reg exp black reg76r smsa76r nearc4 age76 age2, r
testparm nearc4 age76 age2
psc sec12_12_F3 r(F)
reg exp2 black reg76r smsa76r nearc4 age76 age2, r
testparm nearc4 age76 age2
psc sec12_12_F4 r(F)
reg ed76 exp exp2 black reg76r smsa76r nearc4a nearc4b, r
pex sec12_12_fs5
testparm nearc4a nearc4b
psc sec12_12_F5 r(F)

* Table 12.3
ivregress 2sls lwage76 exp exp2 reg76r smsa76r (ed76 = nearc4) if black == 1, r
endoglast
pex sec12_23_robust
ivregress 2sls lwage76 exp exp2 reg76r smsa76r (ed76 = nearc4) if black == 1, vce(jackknife)
endoglast
pex sec12_23_jackknife

* Sections 12.20-12.21
qui ivregress 2sls lwage76 black reg76r smsa76r (ed76 exp exp2 = nearc4a nearc4b age76 age2), r perfect
lincom exp + exp2/5
plc sec12_20_lincom
nlcom -50*_b[exp]/_b[exp2]
pnl sec12_20_nlcom
testparm exp exp2
psc sec12_21_wald r(chi2)

* Section 12.29: control function
qui reg ed76 exp exp2 black reg76r smsa76r nearc4a nearc4b, r
predict double u2, residual
reg lwage76 ed76 exp exp2 black reg76r smsa76r u2, r
pex sec12_29_cf

* Section 12.32: subset overidentification
qui ivregress 2sls lwage76 black reg76r smsa76r (ed76 exp exp2 = nearc4a nearc4b age76 age2), r perfect
qui estat overid, forcenonrobust
scalar sargan1 = r(sargan)
qui ivregress 2sls lwage76 black reg76r smsa76r (ed76 exp exp2 = nearc4a nearc4b age76 age2 daded momed), r perfect
qui estat overid, forcenonrobust
scalar sargan2 = r(sargan)
psc sec12_32_sargan_full sargan2
psc sec12_32_C sargan2 - sargan1

* AJR (2001)
use "$h/AJR2001", clear
reg loggdp risk
pex sec12_24_ajr_ols
reg risk logmort0
pex sec12_24_ajr_fs
predict double u, residual
ivregress 2sls loggdp (risk = logmort0)
pex sec12_24_ajr_iv
reg loggdp risk u
pex sec12_24_ajr_cf

* Angrist-Krueger (1991)
use "$h/AK1991", clear
ivregress 2sls logwage black smsa married i.yob i.region (edu = i.qob#i.yob)
pkeep sec12_35_ak1 edu black smsa married
ivregress 2sls logwage black smsa married i.yob i.region i.state (edu = i.qob#i.yob i.qob#i.state)
pkeep sec12_35_ak2 edu black smsa married
qui reg edu black smsa married i.yob i.region i.qob#i.yob
testparm i.qob#i.yob
psc sec12_35_F1 r(F)
qui reg edu black smsa married i.yob i.region i.state i.qob#i.yob i.qob#i.state
testparm i.qob#i.yob i.qob#i.state
psc sec12_35_F2 r(F)
qui reg edu black smsa married i.yob i.region i.qob
testparm i.qob
psc sec12_35_F3 r(F)
ivregress 2sls logwage black smsa married i.yob i.region (edu = i.qob)
pkeep sec12_35_ak3 edu black smsa married

parity_close
