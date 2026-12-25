* Baum, IMEUS 2e, Chapter 10 -- models of discrete and limited dependent
* variables (author's ch10.do). Numbered ex10_1, ex10_2, ... in the order of
* the do-file. Graphs (marginsplot) are not exported.
clear all
do bm_setup.do
parity_open ch10

use "$im/womenwk", clear
drop if children==5
tabulate work
psumm ex10_1 work age married children education

probit work age i.married i.children education, nolog
pex ex10_2
pnum ex10_2_ll ll e(ll)
margins children
pmg ex10_3
margins, dydx(*)
pmg ex10_4

probit work i.married c.age##i.children education, nolog
pex ex10_5
testparm c.age#i.children
ptest ex10_5_test chi2
margins children, at(age=(20 25 30 35 40)) noatlegend
pmg ex10_6

use "$im/election2024", clear
summarize
psumm ex10_7 Harris Trump Other Total Margin_Change Turnout_Change EV
scalar H_MA = 2126518/3473668
scalar T_MA = 1251303/3473668
pnum ex10_8 H_MA H_MA T_MA T_MA lH log(H_MA/(1-H_MA)) lT log(T_MA/(1-T_MA))

glm Harris Turnout_Change Margin_Change, family(binomial Total) link(logit) irls nolog eform
pex ex10_9
glm Harris Turnout_Change Margin_Change [fw=EV], family(binomial Total) link(logit) irls nolog eform
pex ex10_10

use "$im/womenwk", clear
drop if children==5
logit work age i.married i.children education, nolog
pex ex10_11
margins, dydx(*)
pmg ex10_12
logit, or
margins, dydx(children)
pmg ex10_13

use "$wu/401k", clear
summarize
psumm ex10_14 prate mrate totemp age sole ltotemp
fracreg probit prate mrate c.ltotemp##c.ltotemp c.age i.sole, vce(robust) nolog
pex ex10_15
margins, dydx(mrate age sole)
pmg ex10_16
margins, dyex(ltotemp)
pmg ex10_17
fracreg logit prate mrate c.ltotemp##c.ltotemp c.age i.sole, or vce(robust) nolog
pex ex10_18

use "$im/panel84extract", clear
summarize rating83c ia83 dia
psumm ex10_19 rating83c ia83 dia
tabulate rating83c
ologit rating83c ia83 dia, nolog
pex ex10_20
pnum ex10_20_cuts cut1 _b[/cut1] cut2 _b[/cut2] cut3 _b[/cut3] ll e(ll)
predict spBA_B_C spBAA spAA_A spAAA
psumm ex10_21 spBA_B_C spBAA spAA_A spAAA
summarize spAAA, mean
list sp* rating83c if spAAA==r(max)
summarize spBA_B_C, mean
list sp* rating83c if spBA_B_C==r(max)

use "$im/womenwk", clear
tabulate children
poisson children i.work##i.married education, nolog
pex ex10_22
poisson children i.work##i.married education, vce(robust) nolog
pex ex10_23
margins, dydx(*) vce(unconditional)
pmg ex10_24
* the same margins with the delta-method standard errors
margins, dydx(*)
pmg ex10_24_delta
nbreg children i.work##i.married education, vce(robust) nolog
pex ex10_25
pnum ex10_25_alpha lnalpha_nb _b[/lnalpha] alpha_nb e(alpha)
margins, dydx(*) vce(unconditional)
pmg ex10_26
margins, dydx(*)
pmg ex10_26_delta

use "$im/meps2003_er", clear
summarize
psumm ex10_27 er medicaid actlim totchr phylim
tabulate er
* (tighter than the default stopping rule, which leaves the estimates short of the maximum)
zinb er medicaid actlim totchr, inflate(phylim) vce(robust) nolog tolerance(1e-10) ltolerance(1e-14) nrtolerance(1e-12)
pex ex10_28
* phylim = 1 predicts er > 0 perfectly: its inflation coefficient has no finite
* estimate (this run stops at -15.5), so only the constant is exported
file write pfile "ex10_28_inflate,_cons," %21.0g (_b[inflate:_cons]) "," %21.0g (_se[inflate:_cons]) _n
file write pfile "ex10_28_inflate,_N," %21.0g (e(N)) "," _n
pnum ex10_28_alpha lnalpha_zinb _b[/lnalpha] ll e(ll)

use "$im/laborsub", clear
summarize whrs kl6 k618 wa we
psumm ex10_29 whrs kl6 k618 wa we
regress whrs kl6 k618 wa we if whrs > 0
pex ex10_30
truncreg whrs kl6 k618 wa we, ll(0) nolog
pex ex10_31
pnum ex10_31_sigma sigma_trunc _b[/sigma] ll e(ll)

use "$im/womenwk", clear
summarize lwf age married children education
psumm ex10_32 lwf age married children education
regress lwf age married children education, vce(robust)
pex ex10_33
estimates store OLS
tobit lwf age married children education, ll(0) vce(robust) nolog
pex ex10_34
pnum ex10_34_sigma sigma_tobit sqrt(_b[/var(e.lwf)])
pnum ex10_34_ll ll e(ll)
estimates store Tobit
etable, estimates(OLS Tobit) column(estimates)
margins, dydx(*) predict(pr(0,.)) vce(unconditional)
pmg ex10_35
margins, dydx(*) predict(e(0,.)) vce(unconditional)
pmg ex10_36
margins, dydx(*) predict(pr(0,.))
pmg ex10_35_delta
margins, dydx(*) predict(e(0,.))
pmg ex10_36_delta

use "$im/womenwk", clear
heckman lw education age children, ///
select(age married children education) nolog
pex ex10_37
pex ex10_37_select, eq(select)
pnum ex10_37_aux rho_sel e(rho) sigma_sel e(sigma) lambda_sel e(lambda) ll e(ll)
heckman lw education age children, ///
select(age married children education) twostep
pex ex10_38
pex ex10_38_select, eq(select)
pnum ex10_38_aux rho_sel e(rho) sigma_sel e(sigma) lambda_sel e(lambda)

use "$im/hmda", clear
replace fanfred = . if deny
rename s6 loanamt
rename vr vacancy
rename mi med_income
rename s50 appr_value
rename s17 appl_income
replace appl_income = appl_income/1000
rename s46 debt_inc_r
summarize approve fanfred loanamt vacancy med_income appr_value ///
black appl_income debt_inc_r, separator(0)
psumm ex10_39 approve fanfred loanamt vacancy med_income appr_value black appl_income debt_inc_r
heckprobit fanfred loanamt vacancy med_income appr_value, ///
select(approve = black appl_income debt_inc_r) nolog
pex ex10_40
pex ex10_40_select, eq(approve)
pnum ex10_40_aux rho_sel e(rho) ll e(ll)

* election2024.do: the data set comes from cpr2024.xlsx (import excel ...,
* firstrow; keep State Harris Trump Other Total Margin_Change Turnout_Change EV)
import excel using "$im/cpr2024.xlsx", firstrow clear
keep State Harris Trump Other Total Margin_Change Turnout_Change EV
g d_share = Harris / (Total-Other)
psumm ex10_41 Harris Total EV d_share

parity_close
