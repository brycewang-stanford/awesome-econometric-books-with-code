* Coding for Economists -- generalised regression models (ch04.do).
clear all
do tc_setup.do
parity_open ch04

* logit and probit with marginal effects at the means
import delimited using "$tc/spector.csv", varnames(1) asdouble clear
logit grade gpa tuce psi
pex sec4_1_logit
margins, dydx(*) atmeans post
pex sec4_2_logit_mem
probit grade gpa tuce psi
pex sec4_3_probit
margins, dydx(*) atmeans post
pex sec4_4_probit_mem

* mixed model: pig weights, random intercept and slope, unstructured, REML
import delimited using "$tc/dietox.csv", varnames(1) asdouble clear
mixed weight time || pig: time, covariance(unstructured) reml
pex sec4_5_mixed
* variance components (delta-method standard errors, as mixed displays them)
predict double re_t re_c, reffects
nlcom (vc: exp(2*_b[lns1_1_2:_cons])) (vt: exp(2*_b[lns1_1_1:_cons])) ///
    (cv: tanh(_b[atr1_1_1_2:_cons])*exp(_b[lns1_1_1:_cons] + _b[lns1_1_2:_cons])) ///
    (vr: exp(2*_b[lnsig_e:_cons])), post
pex sec4_5_mixed_vc
bysort pig (time): keep if _n == 1
sort pig
pvar sec4_5_mixed_blup_cons re_c, prefix(pig)
pvar sec4_5_mixed_blup_time re_t, prefix(pig)

* quantile regression at the deciles, and OLS
import delimited using "$tc/engel.csv", varnames(1) asdouble clear
forvalues q = 1/9 {
    qreg foodexp income, quantile(0.`q')
    pex sec4_6_q`q'0
}
regress foodexp income
pex sec4_7_ols

* rolling and recursive regressions (window 25)
import delimited using "$tc/rolling_reg.csv", varnames(1) asdouble clear
tsset t
tempfile base roll rec
save `base'
rolling _b _se, window(25) saving(`roll') nodots: regress target feature0 feature1, noconstant
use `roll', clear
sort start
mkmat _b_feature0 _b_feature1, matrix(B)
mkmat _se_feature0 _se_feature1, matrix(S)
pmat sec4_8_rolling_b B b
pmat sec4_8_rolling_se S se
use `base', clear
rolling _b, window(25) recursive saving(`rec') nodots: regress target feature0 feature1, noconstant
use `rec', clear
sort end
mkmat _b_feature0 _b_feature1, matrix(R)
pmat sec4_9_recursive_b R b
use `base', clear
regress target feature0 feature1, noconstant
pex sec4_9_recursive_final

parity_close
