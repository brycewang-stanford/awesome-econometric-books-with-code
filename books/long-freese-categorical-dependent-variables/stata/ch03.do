* Long and Freese (2014), Chapter 3 -- estimation, testing and fit
* (rm3ch3-esttestfit.do). Results are named sec3_<section>_<what>.
clear all
do lf_setup.do
parity_open ch03

capture program drop pfitb
program define pfitb
    * the measures of fit of -fitstat- after a binary model
    args id
    quietly fitstat, ic
    pnum `id' ll r(ll) ll_0 r(ll_0) lrx2 r(lrx2) r2_mf r(r2_mf) r2_mfadj r(r2_mfadj) ///
        r2_ml r(r2_ml) r2_cu r(r2_cu) r2_mz r(r2_mz) r2_ef r(r2_ef) tjur r(tjur) ///
        r2_ct r(r2_ct) r2_ctadj r(r2_ctadj) aic r(aic) aicbyn r(aicbyn) bic r(bic) ///
        bic_dev r(bic_dev) bic_p r(bic_p) Vystar r(Vystar)
end

* 3.1 ML estimation
use "$lf/binlfp4", clear
logit lfp k5 k618 agecat wc hc lwg inc
pex sec3_1_agecat
logit lfp k5 k618 age wc lwg
pex sec3_1_age
logit lfp k5 k618 age wc lwg if hc == 1
pex sec3_1_hc1
logit lfp k5 k618 age wc lwg if hc == 1, level(90)
matrix T = r(table)
pnum sec3_1_level90 lo_k5 T[5,1] hi_k5 T[6,1] lo_cons T[5,6] hi_cons T[6,6]

* 3.1.5 variable lists: indicator variables and factor-variable notation
drop age3039 age4049 age50plus
generate age3039 = (agecat==1) if agecat < .
generate age4049 = (agecat==2) if agecat < .
generate age50plus = (agecat==3) & agecat < .
logit lfp k5 k618 age4049 age50plus wc hc lwg inc, nolog
pex sec3_1_dummies
logit lfp k5 k618 i.agecat wc hc lwg inc, nolog
pex sec3_1_factor
logit lfp k5 k618 ib3.agecat wc hc lwg inc, nolog
pex sec3_1_base3
logit lfp c.k5 c.k618 i.agecat i.wc i.hc c.lwg c.inc, nolog
pex sec3_1_cnotation

* interactions
generate wcXk5 = wc*k5
logit lfp wc k5 wcXk5 k618 age hc lwg inc, nolog
pex sec3_1_wcXk5
logit lfp i.wc##c.k5 k618 age hc lwg inc, nolog
pex sec3_1_wc_k5
logit lfp c.age##c.age k5 k618 wc hc lwg inc, nolog
pex sec3_1_agesq
logit lfp k5 k618 c.age##c.age##c.age wc hc lwg inc, nolog
pex sec3_1_agecube
logit lfp i.wc##(c.k5 c.k618 c.age i.hc c.lwg c.inc), nolog
pex sec3_1_wc_all
logit lfp i.agecat c.age##c.age, nolog
pex sec3_1_agecat_agesq
* summarize with factor variables
generate double incsq = inc*inc
quietly summarize 2.agecat
local m2 = r(mean)
local s2 = r(sd)
quietly summarize 3.agecat
local m3 = r(mean)
local s3 = r(sd)
quietly summarize inc
local mi = r(mean)
local si = r(sd)
quietly summarize c.inc#c.inc
pnum sec3_1_summarize m2 `m2' s2 `s2' m3 `m3' s3 `s3' minc `mi' sinc `si' mincsq r(mean) sincsq r(sd)

* 3.1.6 the estimation sample
use "$lf/binlfp4-missing", clear
logit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
pex sec3_1_miss_full
logit lfp k5 i.agecat i.wc i.hc lwg inc, nolog
pex sec3_1_miss_nok618
mark nomiss
markout nomiss lfp k5 k618 agecat wc hc lwg inc
quietly count if nomiss == 1
psc sec3_1_nomiss r(N)
logit lfp k5 k618 i.agecat i.wc i.hc lwg inc if nomiss==1, nolog
pex sec3_1_nomiss_full
logit lfp k5 i.agecat i.wc i.hc lwg inc if nomiss==1, nolog
pex sec3_1_nomiss_nok618

* missing values
use "$lf/gsskidvalue4", clear
egen missing = rowmiss(age anykids black degree female kidvalue othrrace ///
    year income91 income)
forvalues j = 0/3 {
    quietly count if missing == `j'
    local n`j' = r(N)
}
pnum sec3_1_rowmiss n0 `n0' n1 `n1' n2 `n2' n3 `n3'
misstable summarize age anykids black degree female kidvalue othrrace ///
    year income91 income, gen(m_)
quietly count if m_income == 1
psc sec3_1_m_income r(N)
logit m_income female black othrrace age, nolog
pex sec3_1_missing_logit
logit m_income female black othrrace age i.degree, nolog
pex sec3_1_missing_degree

* 3.1.7 weights and survey data
use "$lf/svyhrs4", clear
svyset secu [pweight=kwgtr], strata(stratum)
svy: logit arthritis male i.ed3cat age
pex sec3_1_svy
svyset [pweight=kwgtr]
svy: logit arthritis male ib3.ed3cat age
pex sec3_1_svy_wt
logit arthritis male ib3.ed3cat age [pweight=kwgtr]
pex sec3_1_pw
svyset secu
svy: logit arthritis male ib3.ed3cat age
pex sec3_1_svy_cl
logit arthritis male ib3.ed3cat age, cluster(secu)
pex sec3_1_cluster
svyset secu [pweight=kwgtr]
svy: logit arthritis male ib3.ed3cat age
pex sec3_1_svy_clwt
logit arthritis male ib3.ed3cat age [pweight=kwgtr], cluster(secu)
pex sec3_1_pw_cluster

* 3.1.11 stored estimates: the model on wives who attended college
use "$lf/binlfp4", clear
logit lfp k5 if wc==1, nolog
pex sec3_1_wc1
estat summarize
matrix S = r(stats)
pnum sec3_1_wc1_summ m_lfp S[1,1] s_lfp S[1,2] m_k5 S[2,1] s_k5 S[2,2]

* 3.1.12 logit and probit side by side
logit lfp k5 i.agecat i.wc, nolog
pex sec3_1_table_logit
probit lfp k5 i.agecat i.wc, nolog
pex sec3_1_table_probit

* 3.2 Wald tests
logit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
pex sec3_2_base
test k5
ptest sec3_2_k5
test k5 k618
ptest sec3_2_k5_k618
test k5 k618 2.agecat 3.agecat 1.wc 1.hc lwg inc
ptest sec3_2_all
test 2.agecat 3.agecat
ptest sec3_2_agecat
testparm i.agecat
ptest sec3_2_testparm
test k5=k618
ptest sec3_2_k5_eq_k618
test 2.agecat=3.agecat
ptest sec3_2_agecat_eq
test k5=k618
test 1.wc=1.hc, accumulate
ptest sec3_2_accumulate

* LR tests
logit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
estimates store full
logit lfp i.agecat i.wc i.hc lwg inc, nolog
estimates store nokidvars
lrtest full nokidvars
pnum sec3_2_lr_kids stat r(chi2) df r(df) p r(p)
logit lfp, nolog
lrtest full .
pnum sec3_2_lr_null stat r(chi2) df r(df) p r(p)

* 3.3 measures of fit
logit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
pfitb sec3_3_fit_base
generate kids = k5 + k618
logit lfp kids i.agecat i.wc i.hc lwg inc, nolog
pex sec3_3_kids
pfitb sec3_3_fit_kids
logit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
estat classification
pnum sec3_3_classification sens r(P_p1)/100 spec r(P_n0)/100 ppv r(P_1p)/100 npv r(P_0n)/100 correct r(P_corr)/100

* 3.4 estat
estat summarize
matrix S = r(stats)
pmat sec3_4_summ_mean S[1...,1]
pmat sec3_4_summ_sd S[1...,2]
estat ic
matrix S = r(S)
pnum sec3_4_ic ll S[1,3] df S[1,4] aic S[1,5] bic S[1,6]
matrix V = e(V)
local a = V["lfp:k5","lfp:k5"]
local b = V["lfp:k618","lfp:k5"]
local c = V["lfp:inc","lfp:inc"]
local d = V["lfp:_cons","lfp:inc"]
local e = V["lfp:_cons","lfp:_cons"]
pnum sec3_4_vce k5_k5 `a' k618_k5 `b' inc_inc `c' cons_inc `d' cons_cons `e'

parity_close
