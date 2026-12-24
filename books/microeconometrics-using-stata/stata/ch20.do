* Microeconometrics Using Stata (2nd ed.), Chapter 20: count-data models --
* Stata reference run of mus220count.do. Random draws, spost commands
* (countfit, prcounts, prvalue), chi2gof, gnbreg, gsem, qcount and the
* bootstrap are left out.
clear all
do mus_setup.do
parity_open ch20

use "$mus/mus220mepsdocvis", clear
global xlist private medicaid age age2 educyr actlim totchr
psum sec20_3_summ docvis $xlist

* 20.3  Poisson
poisson docvis $xlist, nolog
pex sec20_3_poisson
predict double yphat, n
qui correlate docvis yphat
psc sec20_3_rho2 r(rho)^2
poisson docvis $xlist, vce(robust) nolog
pex sec20_3_poisson_rob
glm docvis $xlist, family(poisson) link(log) robust
pex sec20_3_glm
qui poisson docvis $xlist, vce(robust)
predict double muhat, n
qui generate double ystar = ((docvis - muhat)^2 - docvis)/muhat
regress ystar muhat, noconstant
pex sec20_3_overdisp
psc sec20_3_disptest _b[muhat]/_se[muhat]
qui poisson docvis i.private i.medicaid c.age##c.age educyr i.actlim totchr, vce(robust)
margins, dydx(*)
pmg sec20_3_ame

* 20.4  Negative binomial
nbreg docvis $xlist, vce(robust) nolog
pnz sec20_4_nbreg
psc sec20_4_alpha e(alpha)
predict double ynbhat, n
qui correlate docvis ynbhat
psc sec20_4_rho2 r(rho)^2
poisson docvis $xlist, nolog
predict double p2hat, pr(2)
summarize p2hat
psc sec20_4_p2mean r(mean)
margins, predict(pr(2))
pmg sec20_4_margins_pr2
qui nbreg docvis $xlist, vce(robust)
margins, predict(pr(2)) at(private=1 medicaid=1)
pmg sec20_4_nb_pr2_at
nl (docvis = exp({xb: $xlist} + {constant})), vce(robust) nolog
pall sec20_4_nls

* 20.5  Hurdle models
logit docvis $xlist, nolog vce(robust)
pex sec20_5_logit
hnblogit docvis $xlist, nolog vce(robust)
pnz sec20_5_hurdle
tnbreg docvis $xlist if docvis>0, nolog vce(robust)
pex sec20_5_tnbreg
psc sec20_5_tnbreg_lnalpha _b[/lnalpha]
global xlistfv i.private i.medicaid c.age##c.age educyr i.actlim totchr
qui tnbreg docvis $xlistfv if docvis>0, vce(robust)
margins, dydx(*)
pmg sec20_5_tnbreg_ame

* 20.6  Finite mixtures of Poissons
global xfv i.private i.medicaid c.age##c.age c.educyr i.actlim c.totchr
* the default start stops at a local maximum (log likelihood -12,100.19);
* random starting values reach -11,502.69
* The reference is not the book's default run. The book's command
*   fmm 2, vce(robust): poisson docvis $xfv
* stops at a local maximum (log likelihood -12,100.19); random starting values
* reach a higher one (-11,502.69)
fmm 2, nolog vce(robust) startvalues(randomid, draws(10) seed(1)) emopts(iterate(100)): poisson docvis $xfv
pnz sec20_6_fmm
estat lcmean
matrix b = r(b)
psc sec20_6_lcmean1 b[1,1]
psc sec20_6_lcmean2 b[1,2]
estat lcprob
matrix b = r(b)
psc sec20_6_lcprob1 b[1,1]
psc sec20_6_ll e(ll)
psc sec20_6_ll_default e(ll)

* 20.7  Zero-inflated models: emergency-room visits
use "$mus/mus220mepsemergroom", clear
global xlist1 age actlim totchr
nbreg er $xlist1, nolog vce(robust)
pnz sec20_7_nbreg
zinb er $xlist1, inflate($xlist1) nolog vce(robust)
pnz sec20_7_zinb
psc sec20_7_zinb_ll e(ll)
qui nbreg er $xlist1
estat ic
matrix S = r(S)
psc sec20_7_nb_aic S[1,5]
psc sec20_7_nb_bic S[1,6]
qui zinb er $xlist1, inflate($xlist1) vce(robust)
estat ic
matrix S = r(S)
psc sec20_7_zinb_aic S[1,5]
psc sec20_7_zinb_bic S[1,6]
qui nbreg er age i.actlim totchr, vce(robust)
margins, dydx(*)
pmg sec20_7_nb_me

* 20.8  Endogenous regressor: private insurance
use "$mus/mus220mepsdocvis", clear
global xlist2 medicaid age age2 educyr actlim totchr
regress private $xlist2 income ssiratio, vce(robust)
pex sec20_8_first
predict double lpuhat, residual
poisson docvis private $xlist2 lpuhat, vce(robust) nolog
pex sec20_8_cf
ivpoisson gmm docvis $xlist2 (private = income ssiratio), onestep
pex sec20_8_add1
ivpoisson gmm docvis $xlist2 (private = income ssiratio)
pex sec20_8_add2
ivpoisson gmm docvis $xlist2 (private = income ssiratio), onestep multiplicative
pex sec20_8_mult1
ivpoisson gmm docvis $xlist2 (private = income ssiratio), multiplicative
pex sec20_8_mult2

parity_close
