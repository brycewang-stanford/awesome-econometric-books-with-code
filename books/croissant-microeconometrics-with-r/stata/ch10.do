* Croissant, Microeconometrics with R, Chapter 10 (ch10.do).
clear all
do mx_setup.do
parity_open ch10

* 10.2 mode choice
use "$mx/mode_choice.dta", clear
replace ivtime = ivtime/60
replace ovtime = ovtime/60
replace cost = cost/100*8.42
gen gcost = (ivtime + ovtime)*8 + cost
regress mode gcost
pex sec10_2_lp_m
scalar m_lp = _b[gcost]
probit mode gcost
pex sec10_2_pt_m
scalar m_pt = _b[gcost]*0.4
estimates store pbt_c
scalar b0c = _b[_cons]
scalar bgc = _b[gcost]
logit mode gcost
pex sec10_2_lt_m
pnum sec10_2_mef lp m_lp pt m_pt lt _b[gcost]*0.25
pnum sec10_3_deviance deviance -2*e(ll) null_deviance -2*e(ll_0)
scalar ll_0 = e(ll_0)

* 10.4
logit mode cost ivtime ovtime
pex sec10_4_lgt_unconst
probit mode cost ivtime ovtime
pex sec10_4_pbt_unconst
pex sec10_4_se_hessian
estimates store pbt_u
scalar llu = e(ll)
local N = e(N)
matrix b = e(b)
test ivtime ovtime cost
scalar W = r(chi2)
predict pu, pr
predict xbu, xb
probit mode cost ivtime ovtime, vce(opg)
pex sec10_4_se_opg
probit mode cost ivtime ovtime, vce(robust)
matrix Vs = e(V)*(`N'-1)/`N'
gen one = 1
mata:
X = st_data(., "cost ivtime ovtime one"); xb = st_data(., "xbu")
w = normalden(xb):^2 :/ (normal(xb):*normal(-xb))
st_matrix("Vi", invsym(cross(X, w, X)))
end
local fn : colfullnames b
matrix colnames Vi = `fn'
matrix rownames Vi = `fn'
epost b Vi `N'
pex sec10_4_se_info
epost b Vs `N'
pex sec10_4_se_sandwich
* conditional moment tests (micsr::cmtest) of the unconstrained probit
do mx_cmtest.do
mata: X = st_data(., "cost ivtime ovtime one"); y = st_data(., "mode"); th = st_matrix("b")'
mata: st_numscalar("cmn", cm_stat("probit", th, y, X, "norm", 0)); st_numscalar("cmh", cm_stat("probit", th, y, X, "het", 0))
pnum sec10_4_cmtest norm cmn het cmh
quietly summarize mode
scalar yb = r(mean)
gen e2 = (pu - yb)^2
gen t2 = (mode - yb)^2
gen r2 = (mode - pu)^2
gen cp = (pu - yb)*(mode - yb)
quietly summarize xbu
gen l2 = (xbu - r(mean))^2
foreach v in e2 t2 r2 cp l2 {
    quietly summarize `v'
    scalar s_`v' = r(sum)
}
scalar LR = 2*(llu - ll_0)
pnum sec10_4_fit lnl llu lnl0 ll_0 aic -2*llu+8 mcfadden 1-llu/ll_0 cox_snell 1-exp(-LR/`N') estrella 1-(llu/ll_0)^(-2/`N'*ll_0) cor s_cp^2/s_e2/s_t2 ess s_e2/s_t2 rss 1-s_r2/s_t2 tjur (s_e2/s_t2+1-s_r2/s_t2)/2 mckel_zavo s_l2/(s_l2+`N') wald W/(`N'+W) lr 1-exp(-LR/`N')

* tests
lrtest pbt_c pbt_u
scalar lr = r(chi2)
probit mode gcost ivtime ovtime
test ivtime ovtime
scalar wu2 = r(chi2)
estimates restore pbt_u
test (ivtime = 8*cost) (ovtime = 8*cost)
scalar wlh = r(chi2)
mata:
X2 = st_data(., "one gcost ivtime ovtime"); y = st_data(., "mode")
bc = (st_numscalar("b0c") \ st_numscalar("bgc") \ 0 \ 0)
xbc = X2*bc; q = 2*y :- 1
g = cross(X2, q:*normalden(xbc):/normal(q:*xbc))
w = normalden(xbc):^2 :/ (normal(xbc):*normal(-xbc))
st_numscalar("score", g'*invsym(cross(X2, w, X2))*g)
end
pnum sec10_4_tests lr lr wald_u2 wu2 wald_lh wlh score score

* airbnb (guest_race 1 white 2 black; city 1..5)
use "$mx/airbnb.dta", clear
drop if missing(price) | missing(city)
gen acc = acceptance == 2
gen lprice = log(price)
regress acc i.guest_race lprice i.city
pex sec10_2_lp_a
probit acc i.guest_race lprice i.city
pex sec10_2_pt_a
logit acc i.guest_race lprice i.city
pex sec10_2_lt_a

* 10.5 federiv
use "$mx/federiv.dta", clear
local ex ltass linsown linstown roe mktbk perfor dealdum div i.year
local ins no_emp no_subs no_off ceo_age gap cfa
ivprobit federiv `ex' (eqrat optval bonus = `ins'), twostep
local T _cons _cons eqrat eqrat optval optval bonus bonus
foreach v in ltass linsown linstown roe mktbk perfor dealdum div 2.year 3.year 4.year 5.year {
    local T `T' `v' `v'
}
* Python order: _cons, exogenous, then endogenous (sp.ivprobit)
local T2
foreach v in eqrat optval bonus ltass linsown linstown roe mktbk perfor dealdum div 2.year 3.year 4.year 5.year _cons {
    local T2 `T2' `v' `v'
}
pterms sec10_5_minchisq `T2'
ivprobit federiv `ex' (eqrat optval bonus = `ins')
local T3
foreach v in eqrat optval bonus ltass linsown linstown roe mktbk perfor dealdum div 2.year 3.year 4.year 5.year _cons {
    local T3 `T3' federiv:`v' federiv:`v'
}
pterms sec10_5_ml `T3'
foreach v in eqrat optval bonus {
    quietly regress `v' `ex' `ins'
    predict rho_`v', resid
}
probit federiv eqrat optval bonus `ex' rho_eqrat rho_optval rho_bonus
pex sec10_5_twosteps
test rho_eqrat rho_optval rho_bonus
pnum sec10_5_exog wald r(chi2)

* 10.6 fin_reform (pol 1 center 2 left 3 right)
use "$mx/fin_reform.dta", clear
local x1 rhs1 catchup
local x2 `x1' dum_bop dum_bank recession hinfl
local x3 `x2' dum_1yofc imf usint i.pol open
forvalues k = 1/3 {
    ologit dindx `x`k''
    pex sec10_6_mod`k'
    pcut sec10_6_mod`k'
}

parity_close
