* 陈强《计量经济学及Stata应用》(2nd ed., 2023), Chapter 11 -- binary choice
* models: who survived the Titanic (Chapter_11.do, section 11.9).
* Section 11.1 only draws the probit and logit CDFs (a graph).
clear all
do cq_setup.do
parity_open ch11

* 11.9  sum [fweight=freq] and survival rates by group
use "$cq/titanic.dta", clear
foreach v of varlist * {
    quietly summarize `v' [fweight=freq]
    pnum sec11_9_summ mean_`v' r(mean) sd_`v' r(sd) min_`v' r(min) max_`v' r(max) N_`v' r(N)
}
foreach g in child female class1 class2 class3 class4 {
    quietly summarize survive if `g' [fweight=freq]
    pnum sec11_9_surv_`g' mean r(mean) sd r(sd) N r(N)
}

* Linear probability model, logit (default, robust, odds ratios)
reg survive child female class1 class2 class3 [fweight=freq], r
pex sec11_9_lpm
logit survive child female class1 class2 class3 [fweight=freq], nolog
pex sec11_9_logit
pnum sec11_9_logit_fit ll e(ll) r2_p e(r2_p) chi2 e(chi2)
logit survive child female class1 class2 class3 [fweight=freq], nolog r
pex sec11_9_logit_r
logit survive child female class1 class2 class3 [fweight=freq], or nolog
foreach x in child female class1 class2 class3 {
    pnum sec11_9_logit_or or_`x' exp(_b[`x']) se_`x' exp(_b[`x'])*_se[`x']
}

margins, dydx(*)
pmg sec11_9_logit_ame
margins, dydx(*) atmeans
pmg sec11_9_logit_mem

estat clas
pnum sec11_9_logit_clas correct r(P_corr) sens r(P_p1) spec r(P_n0) ppv r(P_1p) npv r(P_0n)

predict prob
* list prob survive freq if class1==1 & child==0 & female==1  (and class3 men)
summarize prob if class1==1 & child==0 & female==1, meanonly
psc sec11_9_prob_c1_woman r(mean)
summarize prob if class3==1 & child==0 & female==0, meanonly
psc sec11_9_prob_c3_man r(mean)

probit survive child female class1 class2 class3 [fweight=freq], nolog
pex sec11_9_probit
pnum sec11_9_probit_fit ll e(ll) r2_p e(r2_p) chi2 e(chi2)
margins, dydx(*)
pmg sec11_9_probit_ame
estat clas
pnum sec11_9_probit_clas correct r(P_corr) sens r(P_p1) spec r(P_n0) ppv r(P_1p) npv r(P_0n)
predict prob1
corr prob prob1 [fweight=freq]
psc sec11_9_corr r(rho)

parity_close
