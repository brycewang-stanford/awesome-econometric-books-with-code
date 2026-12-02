* 陈强《计量经济学及Stata应用》(2nd ed., 2023), Chapter 12 -- panel data:
* Lin (1992), rural reform and agricultural growth in China (Chapter_12.do,
* section 12.13).
clear all
do cq_setup.do
parity_open ch12

use "$cq/lin_1992.dta", clear
xtset province year
local X ltlan ltwlab ltpow ltfer hrs mipric1 giprice mci ngca
foreach v in ltvfo `X' {
    quietly xtsum `v'
    pnum sec12_13_xtsum_`v' mean r(mean) sd r(sd) sd_b r(sd_b) sd_w r(sd_w) min r(min) max r(max) ///
        min_b r(min_b) max_b r(max_b) min_w r(min_w) max_w r(max_w)
}

* Pooled OLS
reg ltvfo `X', vce(cluster province)
pex sec12_13_ols_cluster
reg ltvfo `X'
pex sec12_13_ols

* Fixed effects (robust = clustered by province), and the usual standard errors
xtreg ltvfo `X', fe r
pex sec12_13_fe_robust
xtreg ltvfo `X', fe
pex sec12_13_fe
pnum sec12_13_fe_stats sigma_u e(sigma_u) sigma_e e(sigma_e) rho_u e(rho) r2_w e(r2_w) r2_b e(r2_b) r2_o e(r2_o) F_f e(F_f)

* LSDV
reg ltvfo `X' i.province, vce(cluster province)
pkeep sec12_13_lsdv `X' _cons

* Wooldridge's test for serial correlation; the regression xtserial, output
* displays is the first-difference regression without a constant
xtserial ltvfo `X', output
pnum sec12_13_xtserial F r(F) corr r(corr)
quietly regress d.(ltvfo `X'), nocons cluster(province)
pex sec12_13_fd
pex sec12_13_fd_panel

* Fixed effects with a time trend
xtreg ltvfo `X' t, fe r
pex sec12_13_fe_trend

* Two-way fixed effects with year dummies (mipric1 and giprice drop out)
tab year, gen(year)
xtreg ltvfo ltlan ltwlab ltpow ltfer hrs mci ngca year2-year18, fe r
pex sec12_13_fe_tw
test year2 year3 year4 year5 year6 year7 year8 year9 year10 year12 year13 year14 year15 year16 year17 year18
pnum sec12_13_fe_tw_test F r(F) p r(p)
xtreg ltvfo ltlan ltwlab ltpow ltfer hrs mci ngca i.year, fe r
pex sec12_13_fe_tw_iyear

* Random effects
xtreg ltvfo ltlan ltwlab ltpow ltfer hrs mci ngca, re r theta
pex sec12_13_re_robust
pnum sec12_13_re_stats theta e(theta) sigma_u e(sigma_u) sigma_e e(sigma_e)
xttest0
psc sec12_13_xttest0 r(lm)
xtreg ltvfo ltlan ltwlab ltpow ltfer hrs mci ngca, re
pex sec12_13_re
estimates store RE
xtreg ltvfo ltlan ltwlab ltpow ltfer hrs mci ngca, mle nolog
pex sec12_13_mle
pnum sec12_13_mle_stats sigma_u e(sigma_u) sigma_e e(sigma_e) rho_u e(rho) ll e(ll) chi2_c e(chi2_c)

* hausman FE RE, constant sigmamore (FE: the fit with all nine regressors)
quietly xtreg ltvfo `X', fe
estimates store FE
hausman FE RE, constant sigmamore
pnum sec12_13_hausman chi2 r(chi2) df r(df)
quietly xtreg ltvfo ltlan ltwlab ltpow ltfer hrs mci ngca, r
xtoverid
pnum sec12_13_xtoverid j r(j) df r(jdf)

* Between estimator
xtreg ltvfo ltlan ltwlab ltpow ltfer hrs mci ngca, be
pex sec12_13_be

parity_close
