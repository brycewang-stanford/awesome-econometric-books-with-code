* Pitblado, Poi and Gould, Maximum Likelihood Estimation with Stata, 5th ed.
* Other examples: the Cox model (mycox), random-effects regression
* (myrereg) and seemingly unrelated regression (mysureg), each checked
* against Stata's built-in command.
clear all
do ml5_setup.do
parity_open ch15

* Cox proportional hazards, Breslow partial likelihood: mycox
use "$data/cancer", clear
mycox studytime i.drug age, failure(died) $tight
pex ex15_1_cox
matrix B0 = e(b)
stset studytime, failure(died)
stcox i.drug age, breslow nohr
same 1e-6

* random-effects linear regression by ML: myrereg (Greene's airline panel)
use "$data/tablef7-1", clear
myrereg lnC lnQ lnPF lf, panel(i) $tight
pex ex15_2_rereg
psc ex15_2_sigma_u exp(_b[/lns_u])
psc ex15_2_sigma_e exp(_b[/lns_e])
matrix B0 = e(b)
xtset i t
xtreg lnC lnQ lnPF lf, mle
assert reldif(_b[lnQ], B0[1,1]) < 1e-6
assert reldif(e(sigma_u), exp(B0[1,5])) < 1e-5
assert reldif(e(sigma_e), exp(B0[1,6])) < 1e-5

* seemingly unrelated regression by ML: mysureg (Grunfeld's five firms).
* Its standard errors come from the observed information of the full
* likelihood (beta and Sigma together), which is not block-diagonal away
* from its expectation; sureg, isure (iterated FGLS, the same estimates)
* gives the GLS variance at the final Sigma. The comparison uses sureg.
use "$data/tablef13-1wide", clear
mysureg (iGM fGM cGM) (iCH fCH cCH) (iGE fGE cGE) (iWE fWE cWE) (iUS fUS cUS), tolerance(1e-10) ltolerance(1e-12)
matrix B0 = e(b)
matrix S0 = e(Sigma)
sureg (iGM fGM cGM) (iCH fCH cCH) (iGE fGE cGE) (iWE fWE cWE) (iUS fUS cUS), isure tolerance(1e-13) iterate(10000)
peqs ex15_3_sureg iGM iCH iGE iWE iUS
matrix S = e(Sigma)
pnum ex15_3_sigma s11 S[1,1] s21 S[2,1] s22 S[2,2] s33 S[3,3] s54 S[5,4] s55 S[5,5]
forvalues j = 1/15 {
    assert reldif(e(b)[1,`j'], B0[1,`j']) < 1e-5
}
assert mreldif(S, S0) < 1e-5

* random-effects regression with a model for ln sigma_e: myrereghet_d0
* (the regressor of the lns_e equation, lnQ, is this port's choice)
use "$data/tablef7-1", clear
global MY_panel i
ml model d0 myrereghet_d0 (xb: lnC = lnQ lnPF lf) (lns_u:) (lns_e: lnQ)
ml maximize, $tight
peqs ex15_4_rereghet xb lns_u lns_e
psc ex15_4_ll e(ll)

parity_close
