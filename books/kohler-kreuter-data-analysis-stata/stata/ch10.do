* Kohler, Kreuter and Haensch, Data Analysis Using Stata, 4th ed.
* Chapter 10 -- Regression models for categorical dependent variables:
* home ownership (data1), survival on the Titanic (titanic2), party
* preference (mlogit) and political interest (ologit). p2.ado is the
* authors' Aldrich-Nelson P2.
clear all
do kk_setup.do
parity_open ch10

use "$dd/data1", clear
generate owner = renttype == 1 if !missing(renttype)
generate age = 2020 - ybirth
generate east = inrange(state, 11, 16) if !missing(state)
generate double hhinc1000 = hhinc/1000

* linear probability model
regress owner age
pex sec10_1_lpm
regress owner age, vce(robust)
pex sec10_1_lpm_robust

* logit and the likelihood ratio test
logit owner age
pex sec10_2_logit_age
estimates store m1
logit owner age hhinc1000 east
pex sec10_2_logit
pnum sec10_2_fit ll e(ll) ll_0 e(ll_0) chi2 e(chi2) r2_p e(r2_p) p2 e(chi2)/(e(chi2)+e(N))
estimates store m2
lrtest m1 m2
pnum sec10_2_lrtest chi2 r(chi2) df r(df) p r(p)

* odds ratios (logistic)
quietly logit owner age hhinc1000 east
foreach v in age hhinc1000 east {
    pnum sec10_2_or `v' exp(_b[`v']) `v'_se exp(_b[`v'])*_se[`v']
}

* predicted probabilities and marginal effects
quietly logit owner age hhinc1000 east
margins, dydx(*)
pmg sec10_3_ame
margins, at(age = (25(25)75))
pmg sec10_3_at
margins, dydx(*) atmeans
pmg sec10_3_mem

* goodness of fit
quietly logit owner age hhinc1000 east
estat gof
pnum sec10_4_gof chi2 r(chi2) df r(df) patterns r(m)
estat gof, group(10)
pnum sec10_4_hl chi2 r(chi2) df r(df) p r(p)
estat classification
pnum sec10_4_class sens r(P_p1) spec r(P_n0) correct r(P_corr)
lroc, nograph
pnum sec10_4_lroc area r(area)

* probit
probit owner age hhinc1000 east
pex sec10_5_probit

* Titanic with (fictitious) age, crtitanic2.do
use "$dd/titanic2", clear
logit survived men age i.class
pex sec10_6_titanic
logit survived i.men##c.age i.class
pex sec10_6_titanic_inter
margins men, at(age = (10 40 70))
pmg sec10_6_titanic_margins

* party preference and political interest
use "$dd/data1", clear
generate age = 2020 - ybirth
generate men = sex == 1
label values pib    // equations named 2 ... 6
mlogit pib men age yedu if inrange(pib, 1, 6), baseoutcome(1)
forvalues k = 2/6 {
    pex sec10_7_mlogit_`k', eq(`k')
}
ologit polint men age yedu
pex sec10_7_ologit
pnum sec10_7_ologit_cut cut1 _b[/cut1] cut2 _b[/cut2] cut3 _b[/cut3]

parity_close
