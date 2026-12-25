* Kleiber and Zeileis, Chapter 5 -- models of microeconometrics (ch05.do).
clear all
do kz_setup.do
parity_open ch05

* 5.2 Binary dependent variables -----------------------------------------
kzload SwissLabor
gen part = participation == "yes"
gen foreignyes = foreign == "yes"
gen age2 = age^2
probit part income age education youngkids oldkids foreignyes age2
pex sec5_2_probit
predict xb, xb
predict p, pr
gen phi = normalden(xb)
quietly summarize phi
psc sec5_2_fav r(mean)
psc sec5_2_r2_mcfadden e(r2_p)
psc sec5_2_deviance -2*e(ll)
* effects at the means, Swiss and foreign
foreach v in income age education youngkids oldkids {
    quietly summarize `v'
    local m_`v' = r(mean)
}
local xbm = _b[_cons] + _b[income]*`m_income' + _b[age]*`m_age' + _b[education]*`m_education' ///
    + _b[youngkids]*`m_youngkids' + _b[oldkids]*`m_oldkids' + _b[age2]*`m_age'^2
pnum sec5_2_av swiss normalden(`xbm') foreign normalden(`xbm'+_b[foreignyes])
gen pred = p > 0.5
foreach t in 0 1 {
    foreach q in 0 1 {
        quietly count if part == `t' & pred == `q'
        file write pfile "sec5_2_confusion,n`t'`q'," %21.0g (r(N)) ",0" _n
    }
}
gen pear = (part - p)^2/(p*(1 - p))
quietly summarize pear
psc sec5_2_pearson r(sum)
gen edu2 = education^2
logit part education edu2
pex sec5_2_logit_edu
logit part age age2
pex sec5_2_logit_age

kzload MurderRates
gen executed = executions > 0
gen southernyes = southern == "yes"
logit executed time income noncauc lfp southernyes
pex sec5_2_murder

* 5.3 Count data ------------------------------------------------------------
kzload RecreationDemand
gen skiyes = ski == "yes"
gen userfeeyes = userfee == "yes"
local X quality skiyes income userfeeyes costC costS costH
poisson trips `X'
pex sec5_3_pois
psc sec5_3_pois_ll e(ll)
predict mu, n
gen z = ((trips - mu)^2 - trips)/mu
forvalues x = 0/9 {
    gen pp`x' = poissonp(mu, `x')
    quietly summarize pp`x'
    file write pfile "sec5_3_expected,e`x'," %21.0g (r(sum)) ",0" _n
}
* AER dispersiontest(): the auxiliary regressions
regress z
pnum sec5_3_disp1 dispersion 1+_b[_cons] z _b[_cons]/_se[_cons]
regress z mu, noconstant
pnum sec5_3_disp2 a _b[mu] z _b[mu]/_se[mu]
poisson trips `X', vce(robust)
pex sec5_3_pois_robust
* sandwich() without the n/(n - 1) factor
local c = sqrt((e(N) - 1)/e(N))
matrix b = e(b)
matrix V = e(V)
local j = 0
foreach v in `X' _cons {
    local ++j
    file write pfile "sec5_3_pois_hc0,`v'," %21.0g (b[1,`j']) "," %21.0g (sqrt(V[`j',`j'])*`c') _n
}
file write pfile "sec5_3_pois_hc0,_N," %21.0g (e(N)) "," _n
poisson trips `X', vce(opg)
pex sec5_3_pois_opg
nbreg trips `X'
pex sec5_3_nb
psc sec5_3_nb_ll e(ll)
* (tighter than the default stopping rule, which leaves the estimates short of the maximum)
zinb trips `X', inflate(quality income) tolerance(1e-10) ltolerance(1e-14) nrtolerance(1e-12)
foreach v in `X' {
    pterm sec5_3_zinb `v' [trips]_b[`v'] [trips]_se[`v']
}
pterm sec5_3_zinb cons [trips]_b[_cons] [trips]_se[_cons]
pterm sec5_3_zinb inflate_quality [inflate]_b[quality] [inflate]_se[quality]
pterm sec5_3_zinb inflate_income [inflate]_b[income] [inflate]_se[income]
pterm sec5_3_zinb inflate_cons [inflate]_b[_cons] [inflate]_se[_cons]
pterm sec5_3_zinb ln_alpha [/]_b[lnalpha] [/]_se[lnalpha]
file write pfile "sec5_3_zinb,_N," %21.0g (e(N)) "," _n
psc sec5_3_zinb_ll e(ll)
gen positive = trips > 0
logit positive quality income
pex sec5_3_hurdle_zero
* the book's hurdle (zero part quality income): the logit and the truncated NB2 separately
pex sec5_3_hurdle_book_zero
tnbreg trips `X' if trips > 0, ll(0)
foreach v in `X' {
    pterm sec5_3_hurdle_count `v' [trips]_b[`v'] [trips]_se[`v']
}
pterm sec5_3_hurdle_count cons [trips]_b[_cons] [trips]_se[_cons]
pterm sec5_3_hurdle_count ln_alpha [/]_b[lnalpha] [/]_se[lnalpha]
file write pfile "sec5_3_hurdle_count,_N," %21.0g (e(N)) "," _n
foreach v in `X' {
    pterm sec5_3_hurdle_book_count `v' [trips]_b[`v'] [trips]_se[`v']
}
pterm sec5_3_hurdle_book_count cons [trips]_b[_cons] [trips]_se[_cons]
pterm sec5_3_hurdle_book_count ln_alpha [/]_b[lnalpha] [/]_se[lnalpha]
file write pfile "sec5_3_hurdle_book_count,_N," %21.0g (e(N)) "," _n

* 5.4 Censored dependent variables -------------------------------------------
kzload Affairs
tobit affairs age yearsmarried religiousness occupation rating, ll(0)
pex sec5_4_tobit
tobit affairs age yearsmarried religiousness occupation rating, ll(0) ul(4)
pex sec5_4_tobit2
tobit affairs age yearsmarried religiousness occupation rating, ll(0) vce(robust)
pex sec5_4_tobit_robust
* linearHypothesis(..., vcov = sandwich): Wald chi2 = r(F) * r(df)
test age occupation
pnum sec5_4_tobit_lh chi2 r(F)*r(df)

* 5.5 Multinomial and ordered responses --------------------------------------
kzload BankWages
keep if gender == "male"
gen jobn = cond(job == "custodial", 0, cond(job == "admin", 1, 2))
gen minorityyes = minority == "yes"
mlogit jobn education minorityyes, baseoutcome(0)
local j = 0
foreach eq in 1 2 {
    foreach v in education minorityyes _cons {
        pterm sec5_5_mnl t`j' [`eq']_b[`v'] [`eq']_se[`v']
        local ++j
    }
}
file write pfile "sec5_5_mnl,_N," %21.0g (e(N)) "," _n
local aic_mnl = -2*e(ll) + 2*e(rank)
estimates store mnl
ologit jobn education minorityyes
pterm sec5_5_polr education _b[education] _se[education]
pterm sec5_5_polr minorityyes _b[minorityyes] _se[minorityyes]
pterm sec5_5_polr cut1 _b[/cut1] _se[/cut1]
pterm sec5_5_polr cut2 _b[/cut2] _se[/cut2]
file write pfile "sec5_5_polr,_N," %21.0g (e(N)) "," _n
pnum sec5_5_aic mnl `aic_mnl' polr -2*e(ll)+2*e(rank)
parity_close
