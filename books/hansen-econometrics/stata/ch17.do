* Hansen, Econometrics, Chapter 17: panel data -- Stata reference run of
* chapter17.do (Tables 17.2 and 17.3). Year-dummy coefficients are not
* compared.
clear all
do hansen_setup.do
parity_open ch17

use "$h/Invest1993", clear
xtset cusip year

* Table 17.2
reg inva L.vala L.debta L.cfa nyseamex i.ardsic, cluster(cusip)
pkeep sec17_8_pooled L.vala L.debta L.cfa nyseamex _cons
xtreg inva L.vala L.debta L.cfa nyseamex i.ardsic, vce(robust)
pkeep sec17_19_re L.vala L.debta L.cfa nyseamex _cons
xtreg inva L.vala L.debta L.cfa, fe vce(robust)
pex sec17_19_fe
xtreg inva L.vala L.debta L.cfa i.year, fe vce(robust)
pkeep sec17_19_fe2 L.vala L.debta L.cfa
gen Lvala = L.vala
gen Ldebta = L.debta
gen Lcfa = L.cfa
xi: xthtaylor inva Lvala Ldebta Lcfa nyseamex i.ardsic i.year, endog(Lvala Ldebta nyseamex) vce(robust)
pkeep sec17_19_ht Lvala Ldebta Lcfa nyseamex

* Table 17.3: system GMM
xi: xtdpd L(0/2).inva i.year, iv(i.year) dgmmiv(inva, lag(2 6)) lgmmiv(inva) twostep vce(robust)
pkeep sec17_41_gmm1 L.inva L2.inva
xi: xtdpd L(0/2).inva L(1/2).vala L(1/2).debta L(1/2).cfa i.year, iv(i.year) ///
    dgmmiv(inva vala debta cfa, lag(2 6)) lgmmiv(inva vala debta cfa) twostep vce(robust)
pkeep sec17_41_gmm2 L.inva L2.inva L.vala L2.vala L.debta L2.debta L.cfa L2.cfa

parity_close
