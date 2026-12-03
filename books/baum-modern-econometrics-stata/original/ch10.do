clear all
set scheme stmono2

use womenwk
drop if children==5
tabulate work
summarize work age i.married i.children education

probit work age i.married i.children education, nolog

margins children
margins, dydx(*)

probit work i.married c.age##i.children education, nolog
testparm c.age#i.children

margins children, at(age=(20 25 30 35 40)) noatlegend
marginsplot, scheme(stmono2) plot1opts(lpattern(solid)) ///
plot2opts(lpattern(dash)) plot3opts(lpattern(shortdash)) ///
plot4opts(lpattern(longdash)) plot5opts(lpattern(dash_dot))

use election2024, clear
summarize

sca H_MA = 2126518/3473668
sca T_MA = 1251303/3473668
di H_MA " " T_MA

di log(H_MA/(1-H_MA))
di log(T_MA/(1-T_MA))

glm Harris Turnout_Change Margin_Change, family(binomial Total) link(logit) irls nolog eform

glm Harris Turnout_Change Margin_Change [fw=EV], family(binomial Total) link(logit) irls nolog eform

use womenwk, clear
drop if children==5
logit work age i.married i.children education, nolog
margins, dydx(*)

logit, or

margins, dydx(children)
marginsplot, xlabel(, angle(45))


webuse 401k, clear
summarize

fracreg probit prate mrate c.ltotemp##c.ltotemp c.age i.sole, vce(robust) nolog
margins, dydx(mrate age sole)
margins, dyex(ltotemp)

fracreg logit prate mrate c.ltotemp##c.ltotemp c.age i.sole, or vce(robust) nolog


use panel84extract, clear
summarize rating83c ia83 dia
tabulate rating83c

ologit rating83c ia83 dia, nolog

predict spBA_B_C spBAA spAA_A spAAA
summarize spAAA, mean
list sp* rating83c if spAAA==r(max)
summarize spBA_B_C, mean
list sp* rating83c if spBA_B_C==r(max)


use womenwk, clear
tabulate children

poisson children i.work##i.married education, nolog

poisson children i.work##i.married education, vce(robust) nolog

margins, dydx(*) vce(unconditional)

nbreg children i.work##i.married education, vce(robust) nolog

margins, dydx(*) vce(unconditional)



use meps2003_er, clear
summarize
tabulate er

zinb er medicaid actlim totchr, inflate(phylim) vce(robust) nolog


use laborsub, clear
summarize whrs kl6 k618 wa we

regress whrs kl6 k618 wa we if whrs > 0

truncreg whrs kl6 k618 wa we, ll(0) nolog

use womenwk, clear
summarize lwf age married children education
regress lwf age married children education, vce(robust)
estimates store OLS

tobit lwf age married children education, ll(0) vce(robust) nolog
estimates store Tobit

etable, estimates(OLS Tobit) column(estimates)

margins, dydx(*) predict(pr(0,.)) vce(unconditional)

margins, dydx(*) predict(e(0,.)) vce(unconditional)


use womenwk, clear
heckman lw education age children, ///
select(age married children education) nolog

heckman lw education age children, ///
select(age married children education) twostep

use hmda, clear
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

heckprobit fanfred loanamt vacancy med_income appr_value, ///
select(approve = black appl_income debt_inc_r) nolog


