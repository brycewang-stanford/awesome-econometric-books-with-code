* Microeconometrics Using Stata (2nd ed.), Chapter 10: introduction to
* nonlinear regression -- Stata reference run of mus210nonlinintro.do.
* Graphs are left out.
clear all
do mus_setup.do
parity_open ch10

use "$mus/mus210mepsdocvisyoung", clear
qui keep if year02 == 1
generate visit = docvis > 0
psum sec10_3_summ visit private chronic female income

* 10.3  Probit
probit visit private chronic female income, vce(robust)
pex sec10_3_probit_rob
probit visit private chronic female income, nolog
pex sec10_3_probit
qui probit visit private chronic female income, vce(robust)
predict double phatprobit, pr
psum sec10_3_phat phatprobit

* 10.4  Marginal effects
qui probit visit private chronic female income, vce(robust)
margins, dydx(*)
pmg sec10_4_ame
qui probit visit i.private i.chronic i.female income, vce(robust)
margins, dydx(*)
pmg sec10_4_ame_fv
probit visit i.private i.chronic i.female income i.private#c.income, vce(robust) nolog
pex sec10_4_probit_int
margins, dydx(*)
pmg sec10_4_ame_int
regress visit private chronic female income, vce(robust)
pex sec10_4_lpm
predict double phatols, xb
psum sec10_4_phatols phatols

* 10.5  Logit
logit visit private chronic female income, vce(robust)
pex sec10_5_logit
margins, dydx(*)
pmg sec10_5_ame
predict double phatlogit, pr
psum sec10_5_phat phatlogit
qui correlate phatprobit phatlogit
psc sec10_5_corr r(rho)

* 10.6  Maximum likelihood by hand, nonlinear least squares and GLM
gen int q = 2*visit - 1
mlexp (ln(normal(q*{xb: private chronic female income _cons}))), vce(robust)
pex sec10_6_mlexp
nl (visit = normal({xb: private chronic female income}+{b0})), vce(robust)
pall sec10_6_nl
glm visit private chronic female income, family(binomial) link(probit) vce(robust)
pex sec10_6_glm

parity_close
