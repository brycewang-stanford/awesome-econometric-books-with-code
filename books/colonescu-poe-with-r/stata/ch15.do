* Colonescu, Principles of Econometrics with R, Chapter 15 (ch15.do).
clear all
do rp_setup.do
parity_open ch15

use "$rp/nls_panel.dta", clear
xtset id year
quietly levelsof id
local G = r(r)
pnum sec15_1_pdim n `G' T 5 N _N

* 15.2 pooled OLS; cluster-robust SEs without the small-sample factor (HC0)
local W educ exper exper2 tenure tenure2 black south union
regress lwage `W'
pex sec15_2_pooled
scalar ssr_po = e(rss)
scalar df_po = e(df_r)
regress lwage `W', vce(cluster id)
scalar adj = sqrt((e(N_clust)-1)/e(N_clust)*(e(N)-e(df_m)-1)/(e(N)-1))
foreach v of local W {
    file write pfile "sec15_2_pooled_cr0,`v'," %21.0g (_b[`v']) "," %21.0g (_se[`v']*adj) _n
}
file write pfile "sec15_2_pooled_cr0,_cons," %21.0g (_b[_cons]) "," %21.0g (_se[_cons]*adj) _n
file write pfile "sec15_2_pooled_cr0,_N," %21.0g (e(N)) "," _n

* 15.3 LSDV on ten individuals, within estimators, F tests
regress lwage ibn.id exper exper2 tenure tenure2 union if id <= 10, noconstant
pex sec15_3_lsdv10
xtreg lwage exper exper2 tenure tenure2 south union, fe
pex sec15_3_within
scalar F_ui = e(F_f)
estimates store fe
xtreg lwage exper exper2 tenure tenure2 union if id <= 10, fe
pex sec15_3_within10
areg lwage exper exper2 tenure tenure2 south union, absorb(id)
scalar F = ((ssr_po - e(rss))/(df_po - e(df_r)))/(e(rss)/e(df_r))
pnum sec15_3_pftest F F df1 df_po-e(df_r) df2 e(df_r) p Ftail(df_po-e(df_r),e(df_r),F)
psc sec15_3_ftest_ui F_ui

* 15.4 random effects, LM test, Hausman, Hausman-Taylor
xtreg lwage `W', re
pex sec15_4_random
pnum sec15_4_random_comp sigma_u e(sigma_u) sigma_e e(sigma_e) theta e(theta)
estimates store re
xttest0
pnum sec15_4_plmtest honda sqrt(r(lm)) LM r(lm)
hausman fe re
psc sec15_4_hausman r(chi2)
xthtaylor lwage `W', endog(educ south)
pex sec15_4_ht

* 15.5 Grunfeld: GE (firm 1) and Westinghouse (firm 2)
use "$rp/grunfeld2.dta", clear
sort firm year
regress inv v k
pex sec15_5_pool
scalar sse_pool = e(rss)
pnum sec15_5_pool_sig2 SSE e(rss) sigma2 e(rss)/e(df_r)
gen d2 = firm == 2
gen vd2 = v*d2
gen kd2 = k*d2
regress inv v d2 k vd2 kd2
pex sec15_5_fe
pnum sec15_5_fe_sig2 SSE e(rss) sigma2 e(rss)/e(df_r)
regress inv v k if firm == 1
pex sec15_5_firm1
scalar sse1 = e(rss)
regress inv v k if firm == 2
pex sec15_5_firm2
scalar sse2 = e(rss)
pnum sec15_5_firm_sig2 sig2_1 sse1/17 sig2_2 sse2/17
scalar F = ((sse_pool - sse1 - sse2)/3)/((sse1 + sse2)/34)
pnum sec15_5_pooltest F F p Ftail(3,34,F)
scalar gq = (sse2/17)/(sse1/17)
pnum sec15_5_gqtest GQ gq p 2*min(F(17,17,gq),Ftail(17,17,gq))

keep inv v k firm year
reshape wide inv v k, i(year) j(firm)
sureg (inv1 v1 k1) (inv2 v2 k2)
pall sec15_5_sur

parity_close
