* Kleiber and Zeileis, Chapter 3 -- linear regression (ch03.do).
clear all
do kz_setup.do
parity_open ch03

* 3.1 Simple linear regression ------------------------------------------
kzload Journals
gen citeprice = price/citations
gen lsubs = log(subs)
gen lciteprice = log(citeprice)
regress lsubs lciteprice
pex sec3_1_jour_lm
estimates store jour_lm
test lciteprice
psc sec3_1_anova r(F)
matrix T = r(table)
regress
matrix T = r(table)
pnum sec3_1_confint lo_cons T[5,2] hi_cons T[6,2] lo_lcp T[5,1] hi_lcp T[6,1]
* prediction at citeprice = 2.11 (one extra row)
local N0 = _N
set obs `= `N0' + 1'
replace lciteprice = log(2.11) in l
predict fit in l, xb
predict sp_ in l, stdp
predict sf_ in l, stdf
local t = invttail(e(df_r), 0.025)
local r = _N
pnum sec3_1_pred fit fit[`r'] se_conf sp_[`r'] lwr_conf fit[`r']-`t'*sp_[`r'] upr_conf fit[`r']+`t'*sp_[`r'] se_pred sf_[`r'] lwr_pred fit[`r']-`t'*sf_[`r'] upr_pred fit[`r']+`t'*sf_[`r']
drop in l
test lciteprice = -0.5
psc sec3_1_linhyp r(F)

* 3.4 weights (Journals data) -------------------------------------------
gen w1 = 1/citeprice^2
gen w2 = 1/citeprice
regress lsubs lciteprice [aweight = w1]
pex sec3_4_wls1
regress lsubs lciteprice [aweight = w2]
pex sec3_4_wls2
quietly regress lsubs lciteprice
predict res, residuals
gen lres2 = log(res^2)
regress lres2 lciteprice
pex sec3_4_auxreg
local g2i = _b[lciteprice]
predict auxfit, xb
gen wf = 1/exp(auxfit)
regress lsubs lciteprice [aweight = wf]
pex sec3_4_fgls1
local g2 = 0
while abs((`g2i' - `g2')/`g2') > 1e-7 | `g2' == 0 {
    local g2 = `g2i'
    capture drop wi resi lres2i
    gen wi = 1/citeprice^`g2'
    quietly regress lsubs lciteprice [aweight = wi]
    predict resi, residuals
    gen lres2i = log(resi^2)
    quietly regress lres2i lciteprice
    local g2i = _b[lciteprice]
}
capture drop wi
gen wi = 1/citeprice^`g2'
regress lsubs lciteprice [aweight = wi]
pex sec3_4_fgls2
psc sec3_4_gamma2 `g2'

* 3.2 Multiple linear regression ----------------------------------------
kzload CPS1988
gen lwage = log(wage)
gen exper2 = experience^2
gen afam = ethnicity == "afam"
regress lwage experience exper2 education afam
pex sec3_2_cps_lm
local mse = e(rmse)^2
estimates store cps_lm
test afam
psc sec3_2_anova_eth r(F)
regress lwage experience exper2 education
pex sec3_2_noeth
* sequential anova
quietly regress lwage
local prev = e(rss)
if missing(`prev') {
    quietly summarize lwage
    local prev = r(Var)*(r(N)-1)
}
local terms experience exper2 education afam
local cur
foreach t of local terms {
    local cur `cur' `t'
    quietly regress lwage `cur'
    file write pfile "sec3_2_anova_seq,`t'," %21.0g ((`prev' - e(rss))/`mse') ",0" _n
    local prev = e(rss)
}

* 3.3 Partially linear model --------------------------------------------
quietly summarize education if afam == 0
local meduc = r(mean)
local N0 = _N
set obs `= `N0' + 63'
gen grid = _n > `N0'
replace experience = -2 + _n - `N0' - 1 if grid
replace exper2 = experience^2 if grid
replace education = `meduc' if grid
replace afam = 0 if grid
kzbs experience, df(5) generate(bs) knotsif(!grid)
regress lwage bs1-bs5 education afam if !grid
pex sec3_3_cps_plm
predict yhat2 if grid, xb
quietly regress lwage experience exper2 education afam if !grid
predict yhat1 if grid, xb
forvalues d = 3/10 {
    capture drop b`d'_*
    kzbs experience, df(`d') generate(b`d'_) knotsif(!grid)
    quietly regress lwage b`d'_* education afam if !grid
    file write pfile "sec3_3_bic,df`d'," %21.0g (-2*e(ll) + ln(e(N))*(e(rank) + 1)) ",0" _n
}
forvalues i = 1/63 {
    local r = `N0' + `i'
    local e = experience[`r']
    file write pfile "sec3_3_pred,quad_x`e'," %21.0g (yhat1[`r']) ",0" _n
}
forvalues i = 1/63 {
    local r = `N0' + `i'
    local e = experience[`r']
    file write pfile "sec3_3_pred,spline_x`e'," %21.0g (yhat2[`r']) ",0" _n
}
drop if grid

* 3.4 Factors and interactions ------------------------------------------
regress lwage experience exper2 education afam c.education#c.afam
pex sec3_4_cps_int
gen cauc = 1 - afam
foreach v in experience exper2 education {
    gen cauc_`v' = cauc*`v'
    gen afam_`v' = afam*`v'
}
regress lwage cauc afam cauc_experience afam_experience cauc_exper2 afam_exper2 cauc_education afam_education, noconstant
pex sec3_4_cps_sep
test (cauc_experience = afam_experience) (cauc_exper2 = afam_exper2) (cauc_education = afam_education)
psc sec3_4_anova_sep r(F)
foreach r in northeast midwest west {
    gen `r' = region == "`r'"
}
regress lwage afam education experience exper2 northeast midwest west
pex sec3_4_cps_region

* 3.5 Time series regression --------------------------------------------
kzload USMacroG
gen t = yq(year, period)
tsset t, quarterly
regress consumption dpi L.dpi
pex sec3_5_cons_lm1
regress consumption dpi L.consumption
pex sec3_5_cons_lm2
regress consumption dpi L.dpi L.consumption
pex sec3_5_cons_lmE
test L.consumption
psc sec3_5_encomp_m1 r(F)
test L.dpi
psc sec3_5_encomp_m2 r(F)

* 3.6 Panel data ---------------------------------------------------------
kzload Grunfeld
keep if inlist(firm, "General Electric", "General Motors", "IBM")
encode firm, gen(fid)
xtset fid year
regress invest value capital
pex sec3_6_pool
predict e, residuals
xtreg invest value capital, fe
pex sec3_6_fe
psc sec3_6_pFtest e(F_f)
estimates store fe
* Wallace-Hussain components from the pooled OLS residuals
bysort fid: egen ebar = mean(e)
bysort fid: egen esum = total(e)
quietly count
local NT = r(N)
quietly levelsof fid
local N = r(r)
local T = `NT'/`N'
gen q1 = (e - ebar)^2
gen q2 = ebar^2
gen e2 = e^2
quietly summarize q1
local s2nu = r(sum)/(`NT' - `N')
quietly summarize q2
local s21 = r(sum)/`N'
local theta = 1 - sqrt(`s2nu'/`s21')
foreach v in invest value capital {
    bysort fid: egen m_`v' = mean(`v')
    gen s_`v' = `v' - `theta'*m_`v'
}
gen c_theta = 1 - `theta'
regress s_invest s_value s_capital c_theta, noconstant
pex sec3_6_re
psc sec3_6_re_theta `theta'
matrix bre = e(b)
matrix Vre = e(V)
* Breusch-Pagan LM and Honda on the pooled residuals
preserve
collapse (sum) esum = e, by(fid)
gen es2 = esum^2
quietly summarize es2
local A = r(sum)
restore
quietly summarize e2
local A = `A'/r(sum)
psc sec3_6_bplm `NT'/(2*(`T'-1))*(`A' - 1)^2
psc sec3_6_honda sqrt(`NT'/(2*(`T'-1)))*(`A' - 1)
* Hausman on the slopes
estimates restore fe
matrix bfe = e(b)
matrix Vfe = e(V)
matrix d = bfe[1, 1..2] - bre[1, 1..2]
* V_fe - V_re is not positive definite: inv(), not invsym(); |H| as R's phtest
matrix H = d*inv(Vfe[1..2, 1..2] - Vre[1..2, 1..2])*d'
psc sec3_6_hausman abs(H[1,1])

* Arellano-Bond, two-step difference GMM with time dummies
kzload EmplUK
foreach v in emp wage capital output {
    gen l`v' = log(`v')
}
xtset firm year
tabulate year, generate(yr)
xtabond2 lemp L(1/2).lemp L(0/1).lwage lcapital L(0/1).loutput yr*, gmm(lemp, lag(2 .)) iv(L(0/1).lwage lcapital L(0/1).loutput yr*) noleveleq twostep robust
pexk sec3_6_empl_ab L.lemp L2.lemp lwage L.lwage lcapital loutput L.loutput
pnum sec3_6_ab_tests hansen e(hansen) ar1 e(ar1) ar2 e(ar2)

* 3.7 SUR -----------------------------------------------------------------
kzload Grunfeld
keep if inlist(firm, "Chrysler", "IBM")
gen f = cond(firm == "Chrysler", "chr", "ibm")
keep invest value capital year f
reshape wide invest value capital, i(year) j(f) string
sureg (investchr valuechr capitalchr) (investibm valueibm capitalibm)
pterm sec3_7_sur value_chr [investchr]_b[valuechr] [investchr]_se[valuechr]
pterm sec3_7_sur capital_chr [investchr]_b[capitalchr] [investchr]_se[capitalchr]
pterm sec3_7_sur value_ibm [investibm]_b[valueibm] [investibm]_se[valueibm]
pterm sec3_7_sur capital_ibm [investibm]_b[capitalibm] [investibm]_se[capitalibm]
pterm sec3_7_sur cons_chr [investchr]_b[_cons] [investchr]_se[_cons]
pterm sec3_7_sur cons_ibm [investibm]_b[_cons] [investibm]_se[_cons]
* the book (systemfit) divides by sqrt((T-k_i)(T-k_j)): sureg, dfk (sp.sureg(dfk=True))
sureg (investchr valuechr capitalchr) (investibm valueibm capitalibm), dfk
pterm sec3_7_sur_dfk value_chr [investchr]_b[valuechr] [investchr]_se[valuechr]
pterm sec3_7_sur_dfk capital_chr [investchr]_b[capitalchr] [investchr]_se[capitalchr]
pterm sec3_7_sur_dfk value_ibm [investibm]_b[valueibm] [investibm]_se[valueibm]
pterm sec3_7_sur_dfk capital_ibm [investibm]_b[capitalibm] [investibm]_se[capitalibm]
pterm sec3_7_sur_dfk cons_chr [investchr]_b[_cons] [investchr]_se[_cons]
pterm sec3_7_sur_dfk cons_ibm [investibm]_b[_cons] [investibm]_se[_cons]

parity_close
