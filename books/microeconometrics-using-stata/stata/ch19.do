* Microeconometrics Using Stata (2nd ed.), Chapter 19: Tobit and selection
* models -- Stata reference run of mus219tobit.do. gsem, heckmancopula (not
* on SSC), xtbalance/xtdescribe and graphs are left out.
clear all
do mus_setup.do
parity_open ch19

use "$mus/mus219mepsambexp", clear
global xlist age female educ blhisp totchr ins
psum sec19_3_summ ambexp $xlist
tobit ambexp $xlist, ll(0) vce(robust)
pex sec19_3_tobit, eq(ambexp)
psc sec19_3_sigma sqrt(_b[/var(e.ambexp)])
predict double yhatlin
psum sec19_3_yhatlin yhatlin
qui tobit ambexp age i.female educ i.blhisp totchr i.ins, ll(0) vce(robust)
margins, dydx(*) predict(e(0,.)) atmeans noatlegend
pmg sec19_3_me_e
margins, dydx(*) predict(ystar(0,.)) atmeans noatlegend
pmg sec19_3_me_ystar
margins, dydx(*) predict(pr(5000,10000)) atmeans noatlegend
pmg sec19_3_me_pr

* truncreg uses numerical derivatives and stops short on this flat likelihood: it is
* continued from its own estimates until the log likelihood no longer rises
quietly truncreg ambexp $xlist, ll(0) nolog vce(robust)
matrix btr = e(b)
truncreg ambexp $xlist, ll(0) nolog vce(robust) from(btr) tolerance(1e-14) ltolerance(1e-16) nonrtolerance iterate(200)
pex sec19_3_truncreg, eq(eq1)
margins, dydx(*) predict(e(0,.)) atmeans noatlegend
pmg sec19_3_truncreg_me
tobit ambexp $xlist, ll(0) nolog
pex sec19_3_tobit_oim, eq(ambexp)

* 19.4  Tobit for logs: censored observations set just below the minimum
capture drop y dy lny
generate y = ambexp
generate dy = ambexp > 0
generate lny = ln(y)
scalar gamma = -0.0000001
replace lny = gamma if lny == .
psum sec19_4_summ y lny dy $xlist
tobit lny $xlist, ll(gamma) vce(robust)
pex sec19_4_tobit_log, eq(lny)
regress lny $xlist, vce(robust)
pex sec19_4_ols_log
tobit lny $xlist, ll(gamma) ul(9.2103404) vce(robust)
pex sec19_4_tobit_two, eq(lny)

* Tests based on generalized residuals (normality, heteroskedasticity)
qui tobit lny $xlist, ll(gamma) vce(robust)
predict double xb, xb
scalar sigma = sqrt(_b[/var(e.lny)])
generate double threshold = (gamma - xb)/sigma
generate double lambda = normalden(threshold)/normal(threshold)
qui generate double uifdyeq1 = (lny - xb)/sigma if dy == 1
qui generate double gres1 = uifdyeq1
qui replace gres1 = -lambda if dy == 0
qui generate double gres2 = uifdyeq1^2 - 1
qui replace gres2 = -threshold*lambda if dy == 0
qui generate double gres3 = uifdyeq1^3
qui replace gres3 = -(2 + threshold^2)*lambda if dy == 0
qui generate double gres4 = uifdyeq1^4 - 3
qui replace gres4 = -(3*threshold + threshold^3)*lambda if dy == 0
foreach var in $xlist {
    generate double score`var' = gres1*`var'
}
generate one = 1
qui regress one gres3 gres4 score* gres1 gres2, noconstant
psc sec19_4_lm_normal e(N)*e(r2)
foreach var in $xlist {
    generate double gres2by`var' = gres2*`var'
}
qui regress one gres2by* score* gres1 gres2, noconstant
psc sec19_4_lm_het e(N)*e(r2)

* 19.5  Two-part model
probit dy $xlist, nolog vce(robust)
pex sec19_5_probit
scalar llprobit = e(ll)
regress lny $xlist if dy == 1, vce(robust)
pex sec19_5_logols
psc sec19_5_lltwopart llprobit + e(ll)
predict double rlambexp, residuals
qui regress lny $xlist if dy == 1
estat hettest
psc sec19_5_hettest r(chi2)
sktest rlambexp
psc sec19_5_sktest r(chi2)

* 19.6  Selection models
foreach z in "" income {
    local tag = cond("`z'" == "", "", "_inc")
    heckman lny $xlist, select(dy = $xlist `z') nolog vce(robust)
    pex sec19_6_ml`tag', eq(lny)
    pex sec19_6_ml_sel`tag', eq(dy)
    psc sec19_6_ml_rho`tag' e(rho)
    psc sec19_6_ml_sigma`tag' e(sigma)
    heckman lny $xlist, select(dy = $xlist `z') twostep
    pex sec19_6_2s`tag', eq(lny)
    psc sec19_6_2s_lambda`tag' e(lambda)
}

* 19.7  Predictions in levels
use "$mus/mus219mepsambexp", clear
capture drop y dy lny
generate y = ambexp
generate dy = ambexp > 0
generate lny = ln(y)
replace lny = -0.0000001 if lny == .
scalar gamma = -0.0000001
qui tobit lny $xlist, ll(gamma) vce(robust)
predict double xb, xb
scalar sigma = sqrt(_b[/var(e.lny)])
generate double threshold = (gamma - xb)/sigma
generate double yhat = exp(xb + 0.5*sigma^2)*(1 - normal((gamma - xb - sigma^2)/sigma))
generate double ytrunchat = yhat/(1 - normal(threshold)) if dy == 1
psum sec19_7_tobit y yhat
psum sec19_7_tobit_pos ytrunchat
qui probit dy $xlist
predict double dyhat, pr
qui regress lny $xlist if dy == 1
predict double xbpos, xb
generate double yhatpos = exp(xbpos + 0.5*e(rmse)^2)
generate double yhat2step = dyhat*yhatpos
psum sec19_7_twopart yhat2step
qui heckman lny $xlist, select(dy = $xlist) vce(robust)
predict double probpos, psel
predict double x1b1, xbsel
predict double x2b2, xb
scalar sig2sq = e(sigma)^2
scalar sig12sq = e(rho)*e(sigma)^2
generate double yhatheck = exp(x2b2 + 0.5*(sig2sq))*(1 - normal(-x1b1 - sig12sq))
psum sec19_7_heck probpos yhatheck

* 19.8  Panel attrition: MABEL doctors, three waves
use "$mus/mus219mabelunbalsmall", clear
drop if lyearn == . | lyhrs == . | expr == . | exprsq == . | hospwork == . | selfempl == .
qui xtset id wave
generate s1 = 0
qui replace s1 = 1 if wave == 1
qui replace s1 = 1 if (wave == 2 & !missing(L.lyearn))
qui replace s1 = 1 if (wave == 3 & !missing(L2.lyearn))
generate s2 = 0
qui replace s2 = 1 if wave == 2
qui replace s2 = 1 if (wave == 1 & !missing(F.lyearn))
qui replace s2 = 1 if (wave == 3 & !missing(L.lyearn))
generate s3 = 0
qui replace s3 = 1 if wave == 3
qui replace s3 = 1 if (wave == 1 & !missing(F2.lyearn))
qui replace s3 = 1 if (wave == 2 & !missing(F.lyearn))
generate balanced = (s1 == 1 & s2 == 1 & s3 == 1)
generate wave2skip = .
qui replace wave2skip = 1 if (s1 == 1 & s2 == 0)
qui replace wave2skip = 0 if (s1 == 1 & s2 == 1)
ttest lyearn if wave == 3, by(wave2skip) unequal
psc sec19_8_ttest r(t)
regress lyearn wave2skip if wave == 3, vce(robust)
pex sec19_8_skip
global x lyhrs expr exprsq hospwork
qui regress lyearn $x, vce(cluster id)
pex sec19_8_ols_unbal
qui xtreg lyearn $x, re vce(robust)
pex sec19_8_re_unbal
qui xtreg lyearn $x, fe vce(robust)
pex sec19_8_fe_unbal
qui regress lyearn $x if balanced == 1, vce(cluster id)
pex sec19_8_ols_bal
qui xtreg lyearn $x if balanced == 1, re vce(robust)
pex sec19_8_re_bal
qui xtreg lyearn $x if balanced == 1, fe vce(robust)
pex sec19_8_fe_bal
global FD D.lyhrs D.expr D.exprsq D.hospwork
sort id wave
qui regress D.lyearn $FD, cluster(id)
pex sec19_8_fd_unbal
qui regress D.lyearn $FD if balanced == 1, cluster(id)
pex sec19_8_fd_bal

* 19.9  Inverse probability weighting (rows filled in)
qui fillin id wave
sort id wave
drop s1 s2 s3
generate s1 = 0
qui replace s1 = 1 if (wave == 1 & !missing(lyearn))
qui replace s1 = 1 if (wave == 2 & !missing(L.lyearn))
qui replace s1 = 1 if (wave == 3 & !missing(L2.lyearn))
generate s2 = 0
qui replace s2 = 1 if wave == 2 & !missing(lyearn)
qui replace s2 = 1 if (wave == 1 & !missing(F.lyearn))
qui replace s2 = 1 if (wave == 3 & !missing(L.lyearn))
generate s3 = 0
qui replace s3 = 1 if (wave == 3 & !missing(lyearn))
qui replace s3 = 1 if (wave == 1 & !missing(F2.lyearn))
qui replace s3 = 1 if (wave == 2 & !missing(F.lyearn))
global IPW L.lyhrs L.expr L.exprsq L.hospwork
probit s2 $IPW if wave == 2
pex sec19_9_probit2
qui predict double s2prob if e(sample) == 1
psum sec19_9_s2prob s2prob
qui generate double s2weight = s2/s2prob if wave == 2
regress D.lyearn $FD [pweight=s2weight] if wave == 2, vce(robust)
pex sec19_9_ipw2
global IPW3 L2.lyhrs L2.expr L2.exprsq L2.hospwork
qui probit s3 $IPW3 if wave == 3 & s2 == 1
qui predict double s3prob if e(sample)
qui generate double s3weight = s3/s3prob if wave == 3
qui regress D.lyearn $FD [pweight=s3weight] if wave == 3, vce(robust)
pex sec19_9_ipw3
qui generate double sweight = .
qui replace sweight = s2weight if wave == 2
qui replace sweight = s3weight if wave == 3
qui regress D.lyearn $FD [pweight=sweight], vce(robust)
pex sec19_9_ipwboth
qui probit s2 $IPW L.selfempl if wave == 2
qui predict double s2probaugment if e(sample)
qui generate double s2relweight = s2prob/s2probaugment
qui regress D.lyearn $FD [pweight=s2relweight] if wave == 2, vce(robust)
pex sec19_9_ipw2aug
qui regress D.lyearn $FD if wave == 2, vce(robust)
pex sec19_9_fd_unw

* 19.10  Selection correction for attrition
generate dsel = .
replace dsel = s2 if wave == 2
replace dsel = s3 if wave == 3
heckman D.lyearn $FD, select(dsel = $IPW L.selfempl) nolog vce(cluster id)
pex sec19_10_heckpool, eq(D_lyearn)
qui heckman D.lyearn $FD if wave == 2, select(s2 = $IPW L.selfempl) mills(mills2) vce(robust)
pex sec19_10_heck2, eq(D_lyearn)
qui heckman D.lyearn $FD if wave == 3, select(s3 = $IPW L.selfempl) mills(mills3) vce(robust)
pex sec19_10_heck3, eq(D_lyearn)
generate double millsp = mills2
replace millsp = mills3 if wave == 3
regress D.lyearn $FD i.wave#c.millsp, vce(cluster id)
pex sec19_10_heckboth
test 2b.wave#c.millsp 3.wave#c.millsp
psc sec19_10_heckboth_test r(F)

parity_close
