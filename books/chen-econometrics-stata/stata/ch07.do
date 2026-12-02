* 陈强《计量经济学及Stata应用》(2nd ed.), Chapter 7 -- heteroskedasticity:
* Breusch-Pagan and White tests and feasible WLS on Nerlove (1963)
* (Chapter_07.do; sections 7.5-7.6; wls_nerlove.do repeats 7.6 and is run once).
clear all
do cq_setup.do
parity_open ch07

* 7.5 OLS, Breusch-Pagan and White tests
use "$cq/nerlove.dta", clear
reg lntc lnq lnpl lnpk lnpf
pex sec7_5_ols
estat hettest, iid
pnum sec7_5_bp_fitted chi2 r(chi2) df r(df)
estat hettest, iid rhs
pnum sec7_5_bp_rhs chi2 r(chi2) df r(df)
estat hettest lnq, iid
pnum sec7_5_bp_lnq chi2 r(chi2) df r(df)
estat imtest, white
pnum sec7_5_white chi2 r(chi2) df r(df)
pnum sec7_5_imtest het r(chi2_h) skew r(chi2_s) kurt r(chi2_k) total r(chi2_t)

* 7.5-7.6 feasible WLS: the log squared residual on lnq
quietly reg lntc lnq lnpl lnpk lnpf
predict e1, residual
gen e2 = e1^2
gen lne2 = log(e2)
reg lne2 lnq
pex sec7_5_aux
reg lne2 lnq, noc
pex sec7_5_aux_noc
predict lne2f
gen e2f = exp(lne2f)
reg lntc lnq lnpl lnpk lnpf [aw=1/e2f]
pex sec7_6_wls
reg lntc lnq lnpl lnpk lnpf [aw=1/e2f], r
pex sec7_6_wls_r

parity_close
