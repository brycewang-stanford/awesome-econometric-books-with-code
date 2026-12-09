* Microeconometrics Using Stata (2nd ed.), Chapter 17: binary outcome models
* -- Stata reference run of mus217binary.do. prvalue,
* prchange, eprobit, locreg and graphs are left out.
clear all
do mus_setup.do
parity_open ch17

use "$mus/mus217hrs", clear
global xlist age hstatusg hhincome educyear married hisp
psum sec17_3_summ ins retire $xlist
logit ins retire $xlist, vce(robust)
pex sec17_4_logit_rob
logit ins retire $xlist
pex sec17_4_logit
probit ins retire $xlist
pex sec17_4_probit
probit ins retire $xlist, vce(robust)
pex sec17_4_probit_rob
regress ins retire $xlist
pex sec17_4_ols
regress ins retire $xlist, vce(robust)
pex sec17_4_ols_rob

* Specification: interactions
global intlist c.age#c.age c.age#i.hstatusg c.age#c.hhincome c.age#c.educyear c.age#i.married c.age#i.hisp
qui logit ins retire $xlist $intlist, vce(robust)
testparm $intlist
psc sec17_4_testparm r(chi2)
qui logit ins retire $xlist $intlist
estimates store B
qui logit ins retire $xlist
lrtest B
psc sec17_4_lrtest r(chi2)
glm ins retire $xlist, link(logit) family(binomial) vce(robust)
pex sec17_4_glm
qui logit ins retire $xlist
estat classification
psc sec17_4_sens r(P_p1)
psc sec17_4_spec r(P_n0)
psc sec17_4_correct r(P_corr)

* Predicted probabilities on household income alone
qui logit ins hhincome
predict double plogit, pr
qui probit ins hhincome
predict double pprobit, pr
qui regress ins hhincome
predict double pols, xb
psum sec17_5_pred ins plogit pprobit pols
qui logit ins hhincome
lroc, nograph
psc sec17_5_auc r(area)
qui logit ins retire $xlist
estat gof, group(4)
psc sec17_5_gof4 r(chi2)
estat gof, group(10)
psc sec17_5_gof10 r(chi2)

* 17.8  Heteroskedastic probit
* the likelihood is flat (Wald chi2 0.96): with the default tolerances Stata stops 1e-3 short
hetprobit ins retire $xlist, het(age chronic) nolog vce(robust) ///
    tolerance(1e-12) ltolerance(1e-14) nrtolerance(1e-12)
pex sec17_8_hetprobit
pex sec17_8_hetprobit_lnsigma, eq(lnsigma)

* 17.6  Marginal effects
qui logit ins retire $xlist, vce(robust)
margins, at(age=65 retire=0 hstatusg=1 hhincome=50 educyear=17 married=1 hisp=0) noatlegend
pmg sec17_6_at
qui logit ins i.retire age i.hstatusg hhincome educyear i.married i.hisp, vce(robust)
margins, dydx(*) noatlegend
pmg sec17_6_ame
margins, dydx(*) atmeans noatlegend
pmg sec17_6_mem
margins, dydx(*) at(retire=1 age=75 hstatusg=1 hhincome=35 educyear=12 married=1 hisp=1) noatlegend
pmg sec17_6_mer

* 17.7  A RESET-type check
qui logit ins retire $xlist
predict double xbhat, xb
generate double xbhatsq = xbhat^2
qui logit ins retire $xlist xbhatsq, vce(robust)
test xbhatsq
psc sec17_7_xbhatsq r(chi2)

* 17.9  Endogenous regressor: log household income
generate double linc = log(hhincome)
global xlist2 female age age2 educyear married hisp white chronic adl hstatusg
probit ins linc $xlist2, vce(robust) nolog
pex sec17_9_probit
global ivlist2 retire sretire
ivprobit ins $xlist2 (linc = $ivlist2), vce(robust) nolog
pex sec17_9_ivprobit, eq(ins)
ivprobit ins $xlist2 (linc = $ivlist2), twostep
pex sec17_9_ivprobit_2s
ivregress 2sls ins $xlist2 (linc = $ivlist2), vce(robust) noheader
endoglast
pex sec17_9_lpm_iv
qui ivregress 2sls ins $xlist2 (linc = $ivlist2), vce(robust)
estat overid
psc sec17_9_overid r(score)
gmm (ins - normal({xb:linc $xlist2 _cons})), instruments($xlist2 $ivlist2)
pall sec17_9_gmm
estat overid
psc sec17_9_gmm_J r(J)

* 17.10  Grouped data by age
use "$mus/mus217hrs", clear
bysort age: egen num_in_cell = count(ins)
bysort age: gen num_ins_in_cell = num_in_cell*ins
sort age
collapse n=num_in_cell r=num_ins_in_cell av_ins=ins av_educyear=educyear av_hstatusg=hstatusg, by(age)
drop if n < 5
psum sec17_10_summ n r av_ins av_educyear av_hstatusg
glm r av_educyear av_hstatusg, family(binomial n) link(logit)
pex sec17_10_glm
nl (av_ins = 1 / (1 + exp(-{xb: av_educyear av_hstatusg} - {b0}))), vce(robust) nolog
pall sec17_10_nl
fracreg logit av_ins av_educyear av_hstatusg, vce(robust) nolog
pex sec17_10_fracreg
regress av_ins av_educyear av_hstatusg, vce(robust)
pex sec17_10_ols

parity_close
