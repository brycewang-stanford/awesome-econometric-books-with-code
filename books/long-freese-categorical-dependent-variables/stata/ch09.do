* Long and Freese (2014), Chapter 9 -- count outcomes (rm3ch9-count.do).
* Results are named sec9_<section>_<what>. mtable / mgen through -margins-.
clear all
do lf_setup.do
parity_open ch09

capture program drop pprs
program define pprs
    * average predicted Pr(y=k), k = 0..9, after the current count model
    args id
    local list
    forvalues k = 0/9 {
        tempvar p`k'
        quietly predict double `p`k'', pr(`k')
        quietly summarize `p`k''
        local list `list' p`k' `=r(mean)'
    }
    pnum `id' `list'
end

* 9.1 the Poisson distribution: an intercept-only model
use "$lf/couart4", clear
tabulate art, missing
poisson art, nolog
pex sec9_1_null
mgen, pr(0/9) meanpred stub(psn)
mkmat psnobeq in 1/10, matrix(OB)
pmat sec9_1_observed OB
pprs sec9_1_predicted

* 9.2 the Poisson regression model
poisson art i.female i.married kid5 phd mentor, nolog
pex sec9_2_prm
listcoef, help
pcol sec9_2_irr r(table) 4
pcol sec9_2_irr_sdx r(table) 5
listcoef, percent
pcol sec9_2_pct r(table) 4
mchange, stat(all)
pcol sec9_2_mchange r(table) Change "Std Err"
margins, at(married=(0 1) female=1 kid5=0) atmeans
pmg sec9_2_mu_married
forvalues k = 0/5 {
    quietly margins, at(married=(0 1) female=1 kid5=0) atmeans predict(pr(`k'))
    pmg sec9_2_pr`k'_married
}
forvalues k = 0/2 {
    predict prob`k', pr(`k')
}
summarize prob0 prob1 prob2
foreach k in 0 1 2 {
    quietly summarize prob`k'
    pnum sec9_2_prob`k' mean r(mean) sd r(sd) min r(min) max r(max)
}
pprs sec9_2_meanpred
* local means for married women by number of young children
quietly margins if married==1 & female==1, at(kid5=(0/3)) atmeans predict(pr(0))
pmg sec9_2_pr0_women

* 9.3 exposure
use "$lf/couexposure4", clear
poisson totalarts kid5 mentor, nolog irr
pex sec9_3_noexp
poisson totalarts kid5 mentor, nolog irr exposure(profage)
pex sec9_3_exposure
poisson totalarts kid5 mentor, nolog irr offset(lnprofage)
pex sec9_3_offset

* 9.4 the negative binomial regression model
use "$lf/couart4", clear
nbreg art i.female i.married kid5 phd mentor, nolog
pex sec9_4_nbreg
pnum sec9_4_alpha disp e(alpha) lndisp _b[/lnalpha] lr_disp e(chi2_c)
estimates store NBRM
poisson art i.female i.married kid5 phd mentor, vce(robust) nolog
pex sec9_4_prm_robust
nbreg art i.female i.married kid5 phd mentor, vce(robust) nolog
pex sec9_4_nbreg_robust
listcoef, percent
pcol sec9_4_nb_pct r(table) 4
quietly poisson art i.female i.married kid5 phd mentor, nolog
estimates store PRM
margins, at(mentor=(0(5)20) female=1 phd=4) atmeans
pmg sec9_4_prm_mentor
estimates restore NBRM
margins, at(mentor=(0(5)20) female=1 phd=4) atmeans
pmg sec9_4_nb_mentor
mchange kid5, amount(one) stat(all) brief
pcol sec9_4_nb_kid5 r(table) Change "Std Err"
forvalues k = 0/7 {
    estimates restore PRM
    quietly margins, atmeans predict(pr(`k'))
    local prm`k' = el(r(b),1,1)
    estimates restore NBRM
    quietly margins, atmeans predict(pr(`k'))
    local nb`k' = el(r(b),1,1)
}
pnum sec9_4_prm_pr07 p0 `prm0' p1 `prm1' p2 `prm2' p3 `prm3' p4 `prm4' p5 `prm5' p6 `prm6' p7 `prm7'
pnum sec9_4_nb_pr07 p0 `nb0' p1 `nb1' p2 `nb2' p3 `nb3' p4 `nb4' p5 `nb5' p6 `nb6' p7 `nb7'
estimates restore PRM
quietly margins, atmeans at(mentor=(0(5)50)) predict(pr(0))
pmg sec9_4_prm_pr0_mentor
estimates restore NBRM
quietly margins, atmeans at(mentor=(0(5)50)) predict(pr(0))
pmg sec9_4_nb_pr0_mentor
pprs sec9_4_nb_meanpred

* 9.5 zero-truncated negative binomial
use "$lf/couart4", clear
drop if art==0
tnbreg arttrunc i.female i.married kid5 phd mentor, nolog irr
pex sec9_5_ztnb
pnum sec9_5_ztnb_alpha disp e(alpha) lndisp _b[/lnalpha] ll e(ll)

* 9.6 the hurdle model: logit for zero vs positive, ZTNB for the positives
use "$lf/couart4", clear
logit art i.female i.married kid5 phd mentor, nolog
pex sec9_6_hurdle_logit
predict Hprobgt0
estimates store Hlogit
tnbreg art i.female i.married kid5 phd mentor if art>0, nolog
pex sec9_6_hurdle_ztnb
estimates store Hztnb
predict Hcrate, cm
gen Hrate = Hcrate * Hprobgt0
quietly summarize Hprobgt0
local p0 = 1 - r(mean)
quietly summarize Hrate
pnum sec9_6_hurdle_pred prob0 `p0' rate r(mean)

* 9.7 zero-inflated models
* (tighter than the default stopping rule, which leaves the estimates short of the maximum)
zip art i.female i.married kid5 phd mentor, ///
    inflate(i.female i.married kid5 phd mentor) nolog tolerance(1e-10) ltolerance(1e-14) nrtolerance(1e-12)
pall sec9_7_zip
psc sec9_7_zip_ll e(ll)
pprs sec9_7_zip_meanpred
estimates store zip
zinb art i.female i.married kid5 phd mentor, ///
    inflate(i.female i.married kid5 phd mentor) nolog
pall sec9_7_zinb
psc sec9_7_zinb_ll e(ll)
pprs sec9_7_zinb_meanpred
estimates store zinb
lrtest zip zinb, force
pnum sec9_7_lr_zip_zinb stat r(chi2) df r(df)
estimates restore zinb
forvalues k = 0/5 {
    quietly margins, at(female=0 married=1 kid5=3 phd=3 mentor=10) ///
        at(female=1 married=1 kid5=3 phd=1 mentor=0) predict(pr(`k'))
    matrix B = r(b)
    pmat sec9_7_zinb_ideal_pr`k' B
}
quietly margins, at(female=0 married=1 kid5=3 phd=3 mentor=10) ///
    at(female=1 married=1 kid5=3 phd=1 mentor=0) predict(pr)
matrix B = r(b)
pmat sec9_7_zinb_ideal_inflate B
zinb art i.female i.married kid5 phd mentor, ///
    inflate(i.female i.married kid5 phd mentor) vce(robust) nolog
pall sec9_7_zinb_robust
quietly poisson art i.female i.married kid5 phd mentor
pprs sec9_7_prm_meanpred

* Vuong tests by hand: ZINB against NBRM
quietly zinb art i.female i.married kid5 phd mentor, ///
    inflate(i.female i.married kid5 phd mentor)
forvalues k = 0/19 {
    quietly predict ZINB`k', pr(`k')
}
quietly nbreg art i.female i.married kid5 phd mentor
forvalues k = 0/19 {
    quietly predict NBRM`k', pr(`k')
}
gen ZINBprobs = .
gen NBRMprobs = .
forvalues k = 0/19 {
    quietly replace ZINBprobs = ZINB`k' if art == `k'
    quietly replace NBRMprobs = NBRM`k' if art == `k'
}
gen mZINB_NBRM = ln(ZINBprobs/NBRMprobs)
quietly summarize mZINB_NBRM
psc sec9_7_vuong_zinb_nbrm (r(mean)*sqrt(r(N)))/r(sd)
quietly zip art i.female i.married kid5 phd mentor, ///
    inflate(i.female i.married kid5 phd mentor)
forvalues k = 0/19 {
    quietly predict ZIP`k', pr(`k')
}
gen ZIPprobs = .
forvalues k = 0/19 {
    quietly replace ZIPprobs = ZIP`k' if art == `k'
}
gen mZINB_ZIP = ln(ZINBprobs/ZIPprobs)
quietly summarize mZINB_ZIP
psc sec9_7_vuong_zinb_zip (r(mean)*sqrt(r(N)))/r(sd)

parity_close
