* Microeconometrics Using Stata (2nd ed.), Chapter 23: parametric models for
* heterogeneity and endogeneity -- Stata reference run of mus223endoghet.do.
* Mixtures of gamma, mlogit, tobit, nbreg and streg classes, sem/gsem and
* eprobit are left out (no StatsPAI counterpart).
clear all
do mus_setup.do
parity_open ch23

* 23.2  Gamma GLM for positive expenditures
use "$mus/mus203mepsmedexp", clear
keep if totexp > 0
psum sec23_2_summ totexp totchr age female educyr private hvgg
glm totexp totchr age female educyr private hvgg, family(gamma) link(log) vce(robust) nolog
pex sec23_2_gamma_rob
estat ic
matrix S = r(S)
psc sec23_2_aic S[1,5]
glm totexp totchr age female educyr private hvgg, family(gamma) link(log) nolog
pex sec23_2_gamma_oim
glm totexp suppins phylim actlim totchr age female income, family(gamma) link(log) vce(robust)
pex sec23_2_gamma2
glm ltotexp suppins phylim actlim totchr age female income, vce(robust)
pex sec23_2_lnormal

* 23.3  Logit mixtures and the Poisson mixtures
use "$mus/mus217hrs", clear
logit ins hstatusg hhincome educyear married
pex sec23_3_logit
fmm 2, nolog vce(robust): logit ins hstatusg hhincome educyear married
pnz sec23_3_fmmlogit
psc sec23_3_fmmlogit_ll e(ll)

use "$mus/mus220mepsdocvis", clear
qui fmm 2, vce(robust): poisson docvis totchr
pnz sec23_3_fmmpois1
psc sec23_3_fmmpois1_ll e(ll)

* 23.7  Mixed-effects count models: Vietnamese pharmacy visits
use "$mus/mus206vlss", clear
drop if missing(lnhhexp) | (lnhhexp > 2.579681 & lnhhexp < 2.579683)
psum sec23_7_summ pharvis lnhhexp illness commune
poisson pharvis lnhhexp illness, vce(cluster commune)
pex sec23_7_poisson
* sp.mepoisson offers only the Laplace approximation with a random slope;
* Stata's Laplace needs -difficult- to converge (the book uses mvaghermite)
mepoisson pharvis lnhhexp illness || commune: illness, intmethod(laplace) difficult
pex sec23_7_mep, eq(pharvis)
psc sec23_7_mep_var_slope _b[/var(illness[commune])]
psc sec23_7_mep_var_cons _b[/var(_cons[commune])]
psc sec23_7_mep_ll e(ll)

* 23.8  Linear structural equations: 3SLS and 2SLS on the Chapter 7 design
import delimited using "$mus/sim_ch07_simeq.csv", clear asdouble
generate double u1 = e1
generate double u2 = 0.7*e1 + sqrt(1 - 0.7^2)*e2
generate double x1 = f1
generate double x2 = 0.3*f1 + sqrt(1 - 0.3^2)*f2
generate double y1 = (1/(1-.25))*(x1 + 1*(x2+u2) + u1)
generate double y2 = 0.25*y1 + 1*x2 + u2
ivregress 2sls y1 (y2 = x2) x1
endoglast
pex sec23_8_2sls
reg3 (y1 = y2 x1) (y2 = y1 x2)
pex sec23_8_3sls_y1, eq(y1)
pex sec23_8_3sls_y2, eq(y2)

parity_close
