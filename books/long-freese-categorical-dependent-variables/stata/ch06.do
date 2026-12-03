* Long and Freese (2014), Chapter 6 -- binary outcomes: interpretation
* (rm3ch6-binary-interp.do). Results are named sec6_<section>_<what>.
* mtable / mgen are run through the equivalent -margins- call; mchange with
* statistics(all) to export its standard errors.
clear all
do lf_setup.do
parity_open ch06

* 6.1 odds ratios and standardized coefficients
use "$lf/binlfp4", clear
logit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
pwcompare agecat, effects eform
quietly pwcompare agecat, effects
matrix T = r(table_vs)'
pcol sec6_1_pw_agecat T b se
listcoef, help
listcoef, reverse
pcol sec6_1_or_rev r(table) 4
pcol sec6_1_or_rev_sdx r(table) 5
listcoef, std help
pcol sec6_1_logit_bstdy r(table) 5
pcol sec6_1_logit_bstdxy r(table) 6
probit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
listcoef, std
pcol sec6_1_probit_bstdy r(table) 5
pcol sec6_1_probit_bstdxy r(table) 6

* 6.2 marginal effects with mchange
logit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
estimates store base
mchange k5 k618, amount(range) brief stat(all)
pcol sec6_2_range_k r(table) Change "Std Err"
mchange inc lwg, amount(range) trim(5) statistics(all) brief
pcol sec6_2_range_trim5 r(table) Change "Std Err"
pcol sec6_2_range_trim5_from r(table) From
pcol sec6_2_range_trim5_to r(table) To
mchange hc wc, stat(all) brief
pcol sec6_2_hcwc r(table) Change "Std Err"
pcol sec6_2_hcwc_from r(table) From
mchange k5 if wc == 1, amount(one) stat(all)
pcol sec6_2_k5_wc1 r(table) Change "Std Err"
mchange, statistics(all) atmeans
pcol sec6_2_atmeans r(table) Change "Std Err"
mchange k5, at(wc=1 hc=1) amount(one) atmeans stat(all)
pcol sec6_2_k5_at r(table) Change "Std Err"
mchange inc, delta(5) amount(delta) at(inc=0 k5=2 wc=0 hc=0) atmeans stat(all)
pcol sec6_2_inc_delta r(table) Change "Std Err"
mchange inc, atmeans stat(all)
pcol sec6_2_inc_atmeans r(table) Change "Std Err"
logit lfp c.inc c.inc#c.inc lwg k5 k618 i.agecat i.wc i.hc , nolog
pex sec6_2_quad
mchange inc lwg, atmeans amount(sd) stat(all)
pcol sec6_2_quad_sd r(table) Change "Std Err"

* 6.3 the distribution of marginal effects
logit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
predict double prhat if e(sample)
gen double mcinc = prhat * (1-prhat) * _b[inc]
summarize mcinc
pnum sec6_3_mcinc mean r(mean) sd r(sd) min r(min) max r(max)
probit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
predict double pbtxb, xb
gen double pbtpdf = normalden(pbtxb)
gen double pbtmcinc = pbtpdf * _b[inc]
pwcorr pbtmcinc mcinc
psc sec6_3_corr r(rho)
logit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
gen wc_orig = wc
replace wc = 0
predict double prhat_wc0
replace wc = 1
predict double prhat_wc1
replace wc = wc_orig
gen double dc_wc = prhat_wc1 - prhat_wc0
summarize dc_wc
pnum sec6_3_dc_wc mean r(mean) sd r(sd) min r(min) max r(max)
margins, dydx(wc)
pmg sec6_3_ame_wc
estimates store mymodel
margins, at(k5=0) at(k5=3) post
pmg sec6_3_k5_03
lincom _b[2._at] - _b[1._at]
plc sec6_3_k5_03_diff
estimates restore mymodel
margins, at() at(inc=gen(inc+1)) post
pmg sec6_3_inc_gen
lincom _b[2._at] - _b[1._at]
plc sec6_3_inc_gen_diff

* 6.4 ideal types
use "$lf/binlfp4", clear
logit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
estimates store base
margins, at(agecat=1 k5=2 k618=0 inc=10 lwg=.75 hc=0 wc=0)
pmg sec6_4_type1
margins, at(agecat=1 k5=2 k618=0 wc=1 hc=1) atmeans
pmg sec6_4_type2
margins, at(agecat=2 k5=0 k618=2 wc=1 hc=1) atmeans
pmg sec6_4_type3
margins, at(agecat=3 k5=0 k618=0 wc=1 hc=1) atmeans
pmg sec6_4_type4
* local means
gen _selYC = agecat==1 & k5==2 & k618==0 & wc==1 & hc==1
gen _selMC = agecat==2 & k5==0 & k618==2 & wc==1 & hc==1
gen _selOC = agecat==3 & k5==0 & k618==0 & wc==1 & hc==1
margins if _selYC==1, atmeans
pmg sec6_4_local2
margins if _selMC==1, atmeans
pmg sec6_4_local3
margins if _selOC==1, atmeans
pmg sec6_4_local4
* tests comparing ideal types
mtable, atmeans post ///
    at(agecat=1 k5=2 k618=0 wc=0 hc=0 lwg=.75 inc=10) ///
    at(agecat=1 k5=2 k618=0 wc=1 hc=1 lwg=1.62 inc=16.64)
mlincom 1 - 2
lincom _b[1._at] - _b[2._at]
plc sec6_4_diff12_fixed
estimates restore base
quietly mtable, atmeans at(agecat=1 k5=2 k618=0 inc=10 lwg=.75 hc=0 wc=0)
local YngLow `r(atspec)'
quietly mtable if _selYC == 1, atmeans
local YngCol `r(atspec)'
quietly mtable if _selMC == 1, atmeans
local MidCol `r(atspec)'
quietly mtable if _selOC == 1, atmeans
local OldCol `r(atspec)'
margins, at(`YngLow') at(`YngCol') at(`MidCol') at(`OldCol') post
pmg sec6_4_types
forvalues j = 2/4 {
    lincom _b[1._at] - _b[`j'._at]
    plc sec6_4_diff1`j'
}
estimates restore base
local j = 0
foreach t in YngLow YngCol MidCol OldCol {
    mchange wc k5, atmeans amount(one) at(``t'') stat(all)
    pcol sec6_4_mchange_`t' r(table) Change "Std Err"
}

* 6.5 tables of predictions
use "$lf/binlfp4", clear
logit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
margins, at(wc=(0 1) k5=(0 1 2 3)) atmeans
pmg sec6_5_wc_k5
margins, dydx(wc) at(k5=(0 1 2 3)) atmeans
pmg sec6_5_dc_k5
margins if agecat == 1, dydx(wc) at(k5=(0 1 2 3)) atmeans
pmg sec6_5_dc_k5_young
margins, dydx(wc) over(k5) atmeans
pmg sec6_5_dc_overk5
* second differences: wc by hc
logit lfp k5 k618 i.agecat wc##hc lwg inc, nolog
pex sec6_5_wchc
estimates store base
margins, dydx(wc) over(hc) post
pmg sec6_5_dc_wc_byhc
lincom _b[1.wc:0.hc] - _b[1.wc:1.hc]
plc sec6_5_second_diff

* 6.6 graphs (the numbers behind them)
use "$lf/binlfp4", clear
logit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
margins, at(inc=(0(5)100) wc=(0 1)) atmeans
pmg sec6_6_inc_wc
margins, dydx(wc) at(inc=(0(5)100)) atmeans
pmg sec6_6_dc_wc_inc
logit lfp k5 k618 i.agecat i.wc i.hc lwg c.inc##c.inc, nolog
margins, at(inc=(0(10)100)) atmeans
pmg sec6_6_quad_inc
logit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
gen inc10k = trunc(inc/10)
margins, over(inc10k) atmeans
pmg sec6_6_local_inc10k

parity_close
