* Microeconometrics Using Stata (2nd ed.), Chapter 21: duration models --
* Stata reference run of mus221duration.do. Graphs, list, stdescribe/stvary
* and the random time-varying regressor are
* left out.
clear all
do mus_setup.do
parity_open ch21

use "$mus/mus221mccall", clear
psum sec21_2_summ spell censor1 ui logwage
stset spell, fail(censor1=1)

* 21.3  Kaplan-Meier
sts generate S = s
sts generate seS = se(s)
forvalues t = 1/10 {
    qui summarize S if _t == `t'
    psc sec21_3_s`t' r(mean)
    qui summarize seS if _t == `t'
    psc sec21_3_se`t' r(mean)
}
stsum, by(ui)
forvalues g = 0/1 {
    qui stsum if ui == `g'
    psc sec21_3_med`g' r(p50)
}

* 21.5  Cox
stcox ui logwage, nohr vce(robust) nolog
pex sec21_5_cox
estat phtest, detail
matrix p = r(phtest)
psc sec21_5_ph_ui p[1,2]
psc sec21_5_ph_logwage p[2,2]
psc sec21_5_ph_global r(chi2)
qui stcox ui logwage, nohr nolog
estat phtest, detail
matrix p = r(phtest)
psc sec21_5_phoim_ui p[1,2]
psc sec21_5_phoim_logwage p[2,2]
psc sec21_5_phoim_global r(chi2)

* 21.6  Competing risks
generate event = 1 if censor1 == 1
replace event = 2 if (censor2 == 1 | censor3 == 1)
stset spell, fail(event=1)
stcrreg ui logwage, compete(event == 2) nolog vce(robust)
pex sec21_6_crr
stset spell, fail(censor1=1)

* 21.7  Parametric models
streg ui logwage, nohr vce(robust) dist(weibull) nolog
pnz sec21_7_weibull_ph
streg ui logwage, vce(robust) dist(weibull) time nolog
pnz sec21_7_weibull_aft
streg ui logwage, nohr dist(weibull) nolog
pnz sec21_7_weibull_oim
streg ui logwage, dist(exponential) nohr vce(robust) nolog
pex sec21_7_expon
streg ui logwage, dist(exponential) time vce(robust) nolog
pex sec21_7_expon_aft
streg ui logwage, dist(loglogistic) vce(robust) nolog
pnz sec21_7_loglogistic
streg ui logwage, dist(lognormal) vce(robust) nolog
pnz sec21_7_lognormal
qui streg i.ui logwage, nohr vce(robust) dist(weibull)
predict double muspell, mean time
psum sec21_7_mu muspell
foreach dist in exponential weibull loglogistic lognormal {
    qui streg ui logwage, dist(`dist') vce(robust) time
    estat ic
    matrix S = r(S)
    psc sec21_7_aic_`dist' S[1,5]
}
streg ui logwage, dist(gompertz) nohr vce(robust) nolog
pnz sec21_7_gompertz
streg ui logwage, dist(weibull) frailty(invgau) nohr vce(robust) nolog
pnz sec21_7_weibull_ig
streg ui logwage, dist(lognormal) frailty(gamma) nolog vce(robust)
pnz sec21_7_frailty

* 21.8  Discrete time: one record per spell-week
use "$mus/mus221mccall", clear
generate id = _n
stset spell, fail(censor1=1) id(id)
qui stsplit t, every(1)
stcox ui logwage, nolog vce(cluster id) nohr
pex sec21_8_cox
generate demploy = 0
replace demploy = 1 if censor1 == 1
logit demploy ui logwage c.t##c.t, vce(cluster id) nolog
pex sec21_8_logit_quad
cloglog demploy ui logwage i.t, vce(cluster id) nolog
pkeep sec21_8_cloglog ui logwage
logit demploy ui logwage i.t, vce(cluster id) nolog
pkeep sec21_8_logit ui logwage
qui cloglog demploy 1.ui logwage i.t, vce(cluster id)
margins, dydx(1.ui logwage)
pmg sec21_8_cloglog_me
qui logit demploy 1.ui logwage i.t, vce(cluster id)
margins, dydx(1.ui logwage)
pmg sec21_8_logit_me

parity_close
