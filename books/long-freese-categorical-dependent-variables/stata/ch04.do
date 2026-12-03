* Long and Freese (2014), Chapter 4 -- methods of interpretation
* (rm3ch4-interp.do). Results are named sec4_<section>_<what>. SPost's
* mtable and mgen are front ends to -margins-: where the book uses them the
* same predictions are exported from the equivalent -margins- call. mchange
* is run with statistics(all) to export its standard errors.
clear all
do lf_setup.do
parity_open ch04

* 4.3 predictions for each observation
use "$lf/binlfp4", clear
logit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
predict prob
summarize prob
pnum sec4_3_prob mean r(mean) sd r(sd) min r(min) max r(max)

* 4.4 predictions at specified values
margins
pmg sec4_4_asobs
margins, atmeans
pmg sec4_4_atmeans
margins, at(k5=1 k618=1 agecat=1 wc=0 hc=0 lwg=1 inc=20)
pmg sec4_4_at_all
margins, at(k5=1 k618=1 agecat=1 wc=0 hc=0) atmeans
pmg sec4_4_at_means
margins, at(k5=1 k618=1 agecat=1 wc=0 hc=0 lwg=1.097 inc=20.13)
pmg sec4_4_at_values
margins, at(k5=1 k618=1 agecat=1 wc=0 hc=0 (mean) lwg inc)
pmg sec4_4_at_mean_kw
margins, at(k5=1 k618=1 agecat=1 wc=0 hc=0 (mean) lwg (median) inc)
pmg sec4_4_at_median
margins, at(k5=1 k618=1 agecat=1 wc=0 hc=0 lwg=1.097)
pmg sec4_4_at_asobs_inc
margins, at(k5=1 k618=1 agecat=1 wc=0 hc=0 lwg=1.097 (asobserved) inc)
pmg sec4_4_at_asobserved
* asobserved by replacing the data
replace k5 = 1
replace k618 = 1
replace agecat = 1
replace wc = 0
replace hc = 0
replace lwg = 1
capture drop prob
predict prob
summarize prob
pnum sec4_4_replace mean r(mean) sd r(sd) min r(min) max r(max)

* multiple predictions
use "$lf/binlfp4", clear
logit lfp k5 k618 age i.wc i.hc lwg inc, nolog
pex sec4_4_age_model
margins, at(wc=0 wc=1) atmeans
margins, at(wc=0) at(wc=1) atmeans
margins, at(wc=(0 1)) atmeans
pmg sec4_4_wc01
margins, at(age=(30(10)60)) atmeans
pmg sec4_4_age
margins, at(age=(30(10)60) wc=(0 1)) atmeans
pmg sec4_4_age_wc
margins, at(wc=0 age=(30(10)60)) at(wc=1 age=(30(10)60)) atmeans noatlegend
pmg sec4_4_wc_age

* predictions for groups
logit lfp k5 age i.wc i.hc, nolog
pex sec4_4_groups_model
margins wc, atmeans
pmg sec4_4_g_at
margins, over(wc) atmeans
pmg sec4_4_g_over
margins if wc==0, atmeans
pmg sec4_4_g_if0
margins if wc==1, atmeans
pmg sec4_4_g_if1

* (advanced) non-default predictions
use "$lf/gssclass4", clear
ologit class i.fem i.white i.year i.ed age inc, nolog
pex sec4_4_ologit
pcut sec4_4_ologit_cuts
margins, predict(outcome(2))
pmg sec4_4_ol_pr2
margins, expression(1-predict(outcome(1)))
pmg sec4_4_ol_1m
margins, expression( predict(outcome(1)) - predict(outcome(#4)) )
pmg sec4_4_ol_d14
use "$lf/binlfp4", clear
logit lfp k5 k618 age i.wc i.hc lwg inc, nolog
margins, expression(1-predict(pr))
pmg sec4_4_expr_1mp
margins, expression(predict(pr)-.5)
pmg sec4_4_expr_half

* tables of predictions with mtable (= margins)
logit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
mtable, at(wc=(0 1) hc=(0 1)) atmeans
quietly margins, at(wc=(0 1) hc=(0 1)) atmeans
pmg sec4_4_mtable_wchc
mtable, at(k5=0 k618=0 wc=(0 1)) atmeans atvars(k5 k618 wc) brief
quietly margins, at(k5=0 k618=0 wc=(0 1)) atmeans
pmg sec4_4_mtable_k
use "$lf/gssclass4", clear
ologit class i.fem i.white i.year i.ed age inc, nolog
mtable, at(fem=(0 1) white=(0 1)) atmeans stat(ci) dec(2)
quietly margins, at(fem=(0 1) white=(0 1)) atmeans
pmg sec4_4_mtable_ol
use "$lf/binlfp4", clear
logit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
mtable, at(k5=(0 1 2 3))
quietly margins, at(k5=(0 1 2 3))
pmg sec4_4_mtable_k5
mtable, at(k5=(0 1 2 3)) atmeans
quietly margins, at(k5=(0 1 2 3)) atmeans
pmg sec4_4_mtable_k5_means

* 4.5 marginal effects
logit lfp k5 i.agecat i.wc inc, nolog
pex sec4_5_model
margins, dydx(*)
pmg sec4_5_dydx
mtable, at(wc=1) rowname(wc=1) statistics(ci) estname(Pr_LFP)
mtable, dydx(wc) statistics(ci) estname(Pr_LFP) brief
quietly margins, dydx(wc)
pmg sec4_5_dydx_wc
margins, at(wc=(1 0)) post
pmg sec4_5_wc10
lincom _b[1._at] - _b[2._at]
plc sec4_5_lincom

* mchange
use "$lf/binlfp4", clear
logit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
mchange, stat(all)
pcol sec4_5_mchange r(table) Change "Std Err"
mchange inc, amount(range) trim(25) stat(all)
pcol sec4_5_mchange_trim r(table) Change "Std Err"
pcol sec4_5_mchange_trim_from r(table) From
mchange inc, amount(sd) delta(5) stat(all)
pcol sec4_5_mchange_sd r(table) Change "Std Err"
mchange inc, amount(all) statistics(all)
pcol sec4_5_mchange_all r(table) Change "Std Err"
pcol sec4_5_mchange_all_from r(table) From
mchange wc, statistics(all)
pcol sec4_5_mchange_wc r(table) Change "Std Err"

* 4.6 plotting predictions (the numbers behind the graphs)
logit lfp k5 k618 age i.wc i.hc lwg inc, nolog
margins, at(age=(20(10)80) wc=(0 1)) atmeans
pmg sec4_6_age_wc
logit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
mgen, at(inc=(0(10)100)) stub(A) atmeans
quietly margins, at(inc=(0(10)100)) atmeans
pmg sec4_6_mgen_inc
forvalues a = 1/3 {
    quietly margins, at(inc=(0(10)100) agecat=`a') atmeans
    pmg sec4_6_mgen_age`a'
}
use "$lf/gssclass4", clear
ologit class i.fem i.white i.year i.ed age inc, nolog
mgen, at(age=(20(10)80)) stub(B) atmeans
quietly margins, at(age=(20(10)80)) atmeans
pmg sec4_6_ol_age

* 4.7 interpretation of parameters: listcoef
use "$lf/science4", clear
regress job i.female i.phdclass mentcit3yr fellow pub1 cit1
pex sec4_7_regress
listcoef, help
pcol sec4_7_bstdx r(table) 4
pcol sec4_7_bstdy r(table) 5
pcol sec4_7_bstdxy r(table) 6
pcol sec4_7_sdx r(table) 7
use "$lf/binlfp4", clear
logit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
listcoef, help
pcol sec4_7_or r(table) 4
pcol sec4_7_or_sdx r(table) 5
listcoef, percent help
pcol sec4_7_pct r(table) 4
pcol sec4_7_pct_sdx r(table) 5

parity_close
