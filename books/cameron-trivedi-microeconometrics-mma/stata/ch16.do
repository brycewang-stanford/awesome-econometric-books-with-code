* Cameron and Trivedi, Chapter 16 -- tobit and selection models: generated
* censored and truncated data (mma16p1tobit.do) and the two-part and sample
* selection models for RAND HIE medical expenditure (mma16p3selection.do).
clear all
do mma_setup.do
parity_open ch16

* ---- 16.2.1 / 16.9.2 generated data, Figure 16.1 and Table 16.? ----
infile e lnwage ystar ytrunc ycens dy using "$mma/mma16p1tobit.asc", clear
regress ystar lnwage, robust
pex sec16_2_ols_latent
regress ycens lnwage, robust
pex sec16_2_ols_censored
regress ytrunc lnwage, robust
pex sec16_2_ols_truncated
tobit ycens lnwage, ll(0)
pex sec16_2_tobit
psc sec16_2_tobit_sigma sqrt(_b[/var(e.ycens)])
psc sec16_2_tobit_ll e(ll)
truncreg ytrunc lnwage, ll(0)
pex sec16_2_truncreg
probit dy lnwage
pex sec16_2_probit
predict probity, xb
gen invmills = normalden(probity)/normal(probity)
regress ytrunc lnwage invmills
pex sec16_2_heckit_byhand
regress ytrunc lnwage invmills, robust
pex sec16_2_heckit_byhand_robust
heckman ytrunc lnwage, select(lnwage) twostep
pex sec16_2_heckman_twostep
psc sec16_2_heckman_twostep_lambda e(lambda)
psc sec16_2_heckman_twostep_rho e(rho)

* ---- 16.6 two-part and selection models: RAND HIE, year 2 ----
use "$mma/randdata.dta", clear
keep if year == 2
drop if educdec == .
rename (meddol binexp lnmeddol linc lfam educdec xage female child fchild black disea physlm hlthg hlthf hlthp idp logc lpi fmde) (MED DMED LNMED LINC LFAM EDUCDEC AGE FEMALE CHILD FEMCHILD BLACK NDISEASE PHYSLIM HLTHG HLTHF HLTHP IDP LC LPI FMDE)
global XLIST LC IDP LPI FMDE PHYSLIM NDISEASE HLTHG HLTHF HLTHP LINC LFAM EDUCDEC AGE FEMALE CHILD FEMCHILD BLACK
* Table 16.? two-part model: probit for any use, OLS of log spending if > 0
probit DMED $XLIST
pex ex16_6_twopart_probit
psc ex16_6_twopart_probit_ll e(ll)
predict probsel, pr
regress LNMED $XLIST
pex ex16_6_twopart_ols
psc ex16_6_twopart_ols_ll e(ll)
local s = e(rmse)
predict pLNMED, xb
estat hettest
psc sec16_6_hettest r(chi2)
gen pMEDall = probsel*exp(pLNMED + `s'^2/2)
quietly summarize pMEDall
pnum sec16_6_twopart_pred mean r(mean) sd r(sd)
* sample selection model by ML and two-step
heckman LNMED $XLIST, select(DMED = $XLIST)
pex ex16_6_heckman_ml
pex ex16_6_heckman_ml_select, eq(DMED)
pnum ex16_6_heckman_ml_aux rho e(rho) sigma e(sigma) lambda e(lambda) ll e(ll)
heckman LNMED $XLIST, select(DMED = $XLIST) twostep
pex ex16_6_heckman_twostep
pnum ex16_6_heckman_twostep_aux rho e(rho) sigma e(sigma) lambda e(lambda)

parity_close
