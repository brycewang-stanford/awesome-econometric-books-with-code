* Chapter 5 -- Subject-specific effects and dynamic models
* Reference run for ch05_subject_specific_effects.py; after the book's ch5.do.
* mixed is run with model-based (for lrtest) and robust standard errors.
do rh_setup
parity_open ch05
use "$ml/wagepan", clear
generate educt = educ - 12
generate yeart = year - 1980
xtset nr year

* 5.2 Random effects
xtreg lwage black hisp union married exper yeart educt, re vce(robust)
pex sec5_2_re_robust
* 5.3.1 Fixed effects
xtreg lwage union married exper, fe vce(robust)
pex sec5_3_fe_robust
* 5.3.2 Hausman test
generate exper_copy = exper
quietly xtreg lwage black hisp union married exper_copy yeart educt, re
estimates store ri
quietly xtreg lwage union married exper, fe
estimates store fi
hausman fi ri
pnum sec5_3_hausman chi2 r(chi2) df r(df) p r(p)
* 5.3.3 Mundlak
egen mn_union = mean(union), by(nr)
egen mn_married = mean(married), by(nr)
xtreg lwage black hisp union married exper yeart educt mn_union mn_married, re vce(robust)
pex sec5_3_mundlak
testparm mn_union mn_married
ptest sec5_3_mundlak_test
* 5.3.4 First differencing
regress D1.(lwage union married), vce(robust)
pex sec5_3_fd

* 5.5.1 Random-coefficient model
mixed lwage black hisp union married exper yeart educt || nr: exper, covariance(unstructured) mle
pex sec5_5_rc
pvc sec5_5_rc_vc
estimates store rc
mixed lwage black hisp union married exper yeart educt || nr:, mle
estimates store ri
lrtest ri rc
pnum sec5_5_lrtest chi2 r(chi2) df r(df)
mixed lwage black hisp union married exper yeart educt || nr: exper, covariance(unstructured) mle vce(robust)
pex sec5_5_rc_robust
mixed lwage black hisp union married exper yeart educt || nr:, mle vce(robust)
pex sec5_5_ri_robust
* 5.5.2 Fixed-coefficient model
xtreg D1.(lwage union married), fe vce(robust)
pex sec5_5_fd_fe

* 5.6 Hausman-Taylor
xthtaylor lwage black hisp union married exper educt, endog(union educt) vce(robust)
pex sec5_6_ht

* 5.4.1 Difference in differences: minimum wage
use "$ml/minwage", clear
xtset store post
generate treated = state*post
xtreg fte post treated, fe vce(robust)
pex sec5_4_did

* 5.7 Instrumental variables: crime
use "$ml/crime", clear
xtset county year
xtreg lcrmrte lprbarr lprbconv lprbpris lavgsen lpolpc ldensity i.year, fe vce(robust)
pex sec5_7_fe
xtivreg lcrmrte lprbconv lprbpris lavgsen ldensity i.year (lprbarr lpolpc = ltaxpc lmix), fe vce(robust)
pex sec5_7_fe2sls
quietly xtivreg lcrmrte lprbconv lprbpris lavgsen ldensity i.year (lprbarr lpolpc = ltaxpc lmix), fe
estimates store fe2sls
* not compared: xtivreg ..., ec2sls and hausman fe2sls ec2sls (sp.xtivreg fails
* with the year dummies, whose panel means do not vary; see the problem report)
xtivreg lcrmrte lprbconv lprbpris lavgsen ldensity lpctmin i.year (lprbarr lpolpc = ltaxpc lmix), ec2sls vce(robust)

* 5.8 Dynamic models
use "$ml/wagepan", clear
generate educt = educ - 12
generate yeart = year - 1980
xtset nr year
regress lwage L.lwage black hisp union married exper yeart educt, vce(robust)
pex sec5_8_lag
ivregress 2sls D1.lwage D1.(union married) (L1D1.lwage = L2.lwage), vce(robust)
pex sec5_8_ah
xtabond lwage union married exper, lags(1) twostep noconstant vce(robust)
pex sec5_8_ab
estat abond
pnum sec5_8_abond z1 r(arm)[1,2] p1 r(arm)[1,3] z2 r(arm)[2,2] p2 r(arm)[2,3]
quietly xtabond lwage union married exper, lags(1) twostep noconstant
estat sargan
pnum sec5_8_sargan chi2 e(sargan) df e(zrank)-e(df_m) p chi2tail(e(zrank)-e(df_m),e(sargan))

parity_close
