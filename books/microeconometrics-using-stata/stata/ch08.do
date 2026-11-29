* Microeconometrics Using Stata (2nd ed.), Chapter 8: linear panel-data
* models, basics -- Stata reference run of mus208panlin.do. Graphs, list,
* xttab/xttrans and the reshape examples (data management) are left out, and
* so is xtreg, pa corr(ar 2) (sp.gee has no AR(2) working correlation).
clear all
do mus_setup.do
parity_open ch08

* 8.3  The PSID wage panel: summaries and pooled OLS
use "$mus/mus208psid", clear
xtset id t
psum sec8_3_summ lwage ed exp exp2 wks south tdum1
foreach v in lwage ed exp wks south {
    qui xtsum `v'
    psc sec8_3_xtsum_`v'_sd r(sd)
    psc sec8_3_xtsum_`v'_sdb r(sd_b)
    psc sec8_3_xtsum_`v'_sdw r(sd_w)
}
regress lwage exp exp2 wks ed, vce(cluster id)
pex sec8_3_ols_cluster
regress lwage exp exp2 wks ed
pex sec8_3_ols
correlate lwage L.lwage
psc sec8_3_corr_lag r(rho)
qui regress lwage exp exp2 wks ed, vce(cluster id)
predict double uhat, residuals
forvalues j = 1/6 {
    qui corr uhat L`j'.uhat
    psc sec8_3_ac_lag`j' r(rho)
}
forvalues s = 2/7 {
    qui corr uhat L1.uhat if t == `s'
    psc sec8_3_ac1_year`s' r(rho)
}

* 8.5  Fixed effects: within, LSDV and areg
xtreg lwage exp exp2 wks ed, fe vce(cluster id)
pex sec8_5_fe_cluster
areg lwage exp exp2 wks ed, absorb(id) vce(cluster id)
pex sec8_5_areg
qui regress lwage exp exp2 wks ed i.id, vce(cluster id)
pkeep sec8_5_lsdv exp exp2 wks ed
xtreg lwage exp exp2 wks ed i.t, fe vce(cluster id)
pkeep sec8_5_twoway exp2 wks

* 8.6  Between and random effects
xtreg lwage exp exp2 wks ed, be
pex sec8_6_be
xtreg lwage exp exp2 wks ed, re vce(cluster id) theta
pex sec8_6_re_cluster
psc sec8_6_re_theta e(theta)
psc sec8_6_re_sigma_u e(sigma_u)
psc sec8_6_re_sigma_e e(sigma_e)
sort id
foreach x of varlist exp exp2 wks ed {
    by id: egen double mean`x' = mean(`x')
}
xtreg lwage exp exp2 wks ed meanexp meanexp2 meanwks meaned, re vce(cluster id)
pkeep sec8_6_mundlak exp exp2 wks meanexp meanexp2 meanwks ed _cons

* 8.7  Comparison of the estimators
global xlist exp exp2 wks ed
xtreg lwage $xlist, fe
pex sec8_7_fe
foreach s in r2_w r2_b r2_o sigma_u sigma_e rho {
    psc sec8_7_fe_`s' e(`s')
}
estimates store FE
xtreg lwage $xlist, fe vce(robust)
pex sec8_7_fe_robust
qui xtreg lwage $xlist, be
foreach s in r2_w r2_b r2_o {
    psc sec8_7_be_`s' e(`s')
}
xtreg lwage $xlist, re
pex sec8_7_re
foreach s in r2_w r2_b r2_o {
    psc sec8_7_re_`s' e(`s')
}
estimates store RE
xtreg lwage $xlist, re vce(robust)
pex sec8_7_re_robust
hausman FE RE, sigmamore
psc sec8_7_hausman r(chi2)
qui regress lwage $xlist meanexp meanexp2 meanwks, vce(cluster id)
test meanexp meanexp2 meanwks
psc sec8_7_hausman_robust r(F)
qui xtreg lwage $xlist, re vce(robust)
xtoverid
psc sec8_7_xtoverid r(j)

* 8.8  Prediction
qui regress lwage exp exp2 wks ed, vce(cluster id)
predict double xbols, xb
qui xtreg lwage exp exp2 wks ed, re
predict double xbre, xb
psum sec8_8_pred xbols xbre
qui correlate lwage xbols
psc sec8_8_corr_ols r(rho)
qui correlate lwage xbre
psc sec8_8_corr_re r(rho)

* 8.9  First differences
sort id t
regress D.(lwage exp exp2 wks ed), vce(cluster id)
pex sec8_9_fd

parity_close
