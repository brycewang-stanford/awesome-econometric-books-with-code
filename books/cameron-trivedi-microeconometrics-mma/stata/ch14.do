* Cameron and Trivedi, Chapter 14.2 -- logit, probit and the linear
* probability model: fishing mode, pier versus charter boat (mma14p1binary.do).
clear all
do mma_setup.do
parity_open ch14

infile mode price crate dbeach dpier dprivate dcharter pbeach ppier pprivate pcharter qbeach qpier qprivate qcharter income using "$mma/Nldata.asc", clear
keep if mode == 2 | mode == 4
gen charter = mode == 4
gen lnrelp = ln(pcharter/ppier)
summarize charter pcharter ppier lnrelp
* Table 14.2
logit charter lnrelp
pex ex14_2_logit
psc ex14_2_logit_ll e(ll)
predict plogit, pr
probit charter lnrelp
pex ex14_2_probit
psc ex14_2_probit_ll e(ll)
predict pprobit, pr
regress charter lnrelp
pex ex14_2_ols
predict pols
logit charter lnrelp, robust
pex ex14_2_logit_robust
probit charter lnrelp, robust
pex ex14_2_probit_robust
regress charter lnrelp, robust
pex ex14_2_ols_robust
foreach v in plogit pprobit pols {
    quietly summarize `v'
    pnum sec14_2_pred_`v' mean r(mean) sd r(sd) min r(min) max r(max)
}
* marginal effects (book text): average and at the mean
logit charter lnrelp
margins, dydx(lnrelp)
matrix T = r(table)
file write pfile "sec14_2_logit_ame,lnrelp," %21.0g (T[1,1]) "," %21.0g (T[2,1]) _n
margins, dydx(lnrelp) atmeans
matrix T = r(table)
file write pfile "sec14_2_logit_mem,lnrelp," %21.0g (T[1,1]) "," %21.0g (T[2,1]) _n
probit charter lnrelp
margins, dydx(lnrelp)
matrix T = r(table)
file write pfile "sec14_2_probit_ame,lnrelp," %21.0g (T[1,1]) "," %21.0g (T[2,1]) _n
margins, dydx(lnrelp) atmeans
matrix T = r(table)
file write pfile "sec14_2_probit_mem,lnrelp," %21.0g (T[1,1]) "," %21.0g (T[2,1]) _n

parity_close
