* Long and Freese (2014), Chapter 5 -- binary outcomes: estimation, testing
* and fit (rm3ch5-binary-esttestfit.do). Results are named sec5_<section>_<what>.
clear all
do lf_setup.do
parity_open ch05

capture program drop pfitb
program define pfitb
    args id
    quietly fitstat, ic
    pnum `id' ll r(ll) ll_0 r(ll_0) lrx2 r(lrx2) r2_mf r(r2_mf) r2_mfadj r(r2_mfadj) ///
        r2_ml r(r2_ml) r2_cu r(r2_cu) r2_mz r(r2_mz) r2_ef r(r2_ef) tjur r(tjur) ///
        r2_ct r(r2_ct) r2_ctadj r(r2_ctadj) aic r(aic) aicbyn r(aicbyn) bic r(bic) ///
        bic_dev r(bic_dev) bic_p r(bic_p) Vystar r(Vystar)
end

* 5.2 logit and probit
use "$lf/binlfp4", clear
logit lfp k5 k618 i.agecat i.wc i.hc lwg inc
pex sec5_2_logit
probit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
pex sec5_2_probit
* observations predicted perfectly: k5_3 is dropped with the 3 women it predicts
tab lfp k5
logit lfp k5_1 k5_2 k5_3, or nolog
pex sec5_2_perfect
logit lfp k5_1 k5_2 k5_3, or asis nolog

* 5.3 hypothesis tests
logit lfp k5 i.wc i.hc k618 i.agecat lwg inc, nolog
pex sec5_3_reordered
test k5
ptest sec5_3_k5
psc sec5_3_k5_z sqrt(r(chi2))
test 1.wc
ptest sec5_3_wc
logit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
estimates store Mfull
logit lfp k618 i.agecat i.wc i.hc lwg inc, nolog
estimates store Mnok5
lrtest Mfull Mnok5
pnum sec5_3_lr_k5 stat r(chi2) df r(df) p r(p)
estimates restore Mfull
test 1.hc 1.wc
ptest sec5_3_hc_wc
test 1.hc = 1.wc
ptest sec5_3_hc_eq_wc
test 2.agecat 3.agecat
ptest sec5_3_agecat
testparm i.agecat
ptest sec5_3_testparm
logit lfp k5 k618 i.agecat lwg inc, nolog
estimates store Mnowchc
lrtest Mfull Mnowchc
pnum sec5_3_lr_wchc stat r(chi2) df r(df) p r(p)
logit lfp, nolog
estimates store Mconstant
lrtest Mfull Mconstant
pnum sec5_3_lr_null stat r(chi2) df r(df) p r(p)

* 5.4 predicted probabilities, residuals and influence
logit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
predict prlogit
summarize prlogit
pnum sec5_4_prlogit mean r(mean) sd r(sd) min r(min) max r(max)
probit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
predict prprobit
summarize prprobit
pnum sec5_4_prprobit mean r(mean) sd r(sd) min r(min) max r(max)
pwcorr prlogit prprobit
psc sec5_4_corr r(rho)
logit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
predict rstd, rstandard
summarize rstd
pnum sec5_4_rstd mean r(mean) sd r(sd) min r(min) max r(max)
quietly count if rstd>1.7 | rstd<-1.7
psc sec5_4_rstd_large r(N)
sort inc, stable
generate index = _n
pnum sec5_4_obs142 rstd rstd[142] inc inc[142] k5 k5[142]
predict deltabeta, dbeta
summarize deltabeta
pnum sec5_4_dbeta mean r(mean) sd r(sd) min r(min) max r(max)
* least likely observations: the five smallest probabilities of the outcome observed
logit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
leastlikely k5 k618 wc agecat
predict pr1
generate probobs = cond(lfp==1, pr1, 1-pr1)
forvalues y = 0/1 {
    preserve
    keep if lfp == `y'
    sort probobs
    pnum sec5_4_leastlikely`y' p1 probobs[1] p2 probobs[2] p3 probobs[3] p4 probobs[4] p5 probobs[5]
    restore
}

* 5.5 measures of fit
quietly logit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
estimates store model1
pfitb sec5_5_fit1
quietly logit lfp k5 i.agecat i.wc c.inc##c.inc, nolog
estimates store model2
pex sec5_5_model2
pfitb sec5_5_fit2
estimates restore model1
quietly fitstat, save ic
estimates restore model2
fitstat, diff ic
logit lfp k5 k618 i.agecat i.wc i.hc lwg inc, nolog
estat ic
matrix S = r(S)
pnum sec5_5_ic1 ll S[1,3] aic S[1,5] bic S[1,6]
logit lfp k5 i.agecat i.wc c.inc##c.inc, nolog
estat ic
matrix S = r(S)
pnum sec5_5_ic2 ll S[1,3] aic S[1,5] bic S[1,6]

* Hosmer-Lemeshow
logit lfp k5 k618 i.agecat i.wc i.hc lwg c.inc, nolog
estat gof, group(10)
pnum sec5_5_hl10 stat r(chi2) df r(df) p chi2tail(r(df),r(chi2))
forvalues g = 5/15 {
    quietly estat gof, group(`g')
    local hl`g' = r(chi2)
}
pnum sec5_5_hl_groups g5 `hl5' g6 `hl6' g7 `hl7' g8 `hl8' g9 `hl9' g10 `hl10' ///
    g11 `hl11' g12 `hl12' g13 `hl13' g14 `hl14' g15 `hl15'

parity_close
