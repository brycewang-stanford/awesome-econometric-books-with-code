* Principles of Econometrics (5th ed.), Chapter 8: heteroskedasticity --
* Stata reference run of chap08.do (Adkins and Hill).
clear all
do poe_setup.do
parity_open ch08

* Examples 8.1-8.3  OLS, robust standard errors, and GLS with var = sigma^2 income
use "$poe/food", clear
regress food_exp income
pex ex8_1
predict ehat, res
reg food_exp income, vce(robust)
pex ex8_2
gen ystar = food_exp/sqrt(income)
gen x1star = 1/sqrt(income)
gen x2star = income/sqrt(income)
reg ystar x1star x2star, noconstant
pex ex8_3_transformed
reg food_exp income [aweight=1/income]
pex ex8_3_wls
reg food_exp income [aweight=1/income], vce(robust)
pex ex8_3_wls_robust

* Example 8.4  Feasible GLS with var = exp(a1 + a2 ln(income))
gen z2 = ln(income)
gen lehat_sq = ln(ehat^2)
reg lehat_sq z2
pex ex8_4_variance
predict sighat, xb
gen wt = exp(sighat)
regress food_exp income [aweight=(1/wt)]
pex ex8_4_fgls
hetregress food_exp income, twostep het(z2)
pex ex8_4_het2
pex ex8_4_het2_lnsig2, eq(lnsigma2)
hetregress food_exp income, het(z2)
pex ex8_4_hetml
pex ex8_4_hetml_lnsig2, eq(lnsigma2)
psc ex8_4_hetml_lr e(chi2_c)

* Example 8.5  A heteroskedastic partition: metropolitan and rural wages
use "$poe/cps5_small", clear
keep if midwest == 1
regress wage educ exper metro, vce(robust)
pex ex8_5_robust
predict ehat, resid
gen lehat2 = ln(ehat^2)
reg lehat2 metro
pex ex8_5_variance
gen h = exp(_b[metro]*metro)
regress wage educ exper metro [aweight=1/h]
pex ex8_5_fgls
regress wage educ exper metro [aweight=1/h], vce(robust)
pex ex8_5_fgls_robust
hetregress wage educ exper metro, twostep het(metro)
pex ex8_5_het2
pex ex8_5_het2_lnsig2, eq(lnsigma2)
hetregress wage educ exper metro, het(metro)
pex ex8_5_hetml
pex ex8_5_hetml_lnsig2, eq(lnsigma2)
psc ex8_5_hetml_lr e(chi2_c)

* Examples 8.6-8.7  Goldfeld-Quandt tests
regress wage educ exper if metro == 0
scalar sig2_r = e(rmse)^2
scalar df_r = e(df_r)
regress wage educ exper if metro == 1
psc ex8_6_gq e(rmse)^2/sig2_r
psc ex8_6_f975 invFtail(e(df_r), df_r, .025)
use "$poe/food", clear
sort income, stable
reg food income in 1/20
scalar sig2_1 = e(rmse)^2
reg food income in 21/40
psc ex8_7_gq e(rmse)^2/sig2_1

* Example 8.8  Breusch-Pagan and White tests for entertainment expenditure
use "$poe/cex5_small", clear
keep if entert > 0
gen lentert = ln(entert)
reg entert income college advanced
pex ex8_8
estat hettest income, iid
psc ex8_8_bp r(chi2)
estat imtest, white
psc ex8_8_white r(chi2)
reg lentert income college advanced
pex ex8_8_log
estat hettest income, iid
psc ex8_8_log_bp r(chi2)
estat imtest, white
psc ex8_8_log_white r(chi2)

* Example 8.9  The linear probability model: robust and GLS
use "$poe/coke", clear
quietly regress coke pratio disp_coke disp_pepsi
estat imtest, white
psc ex8_9_white r(chi2)
reg coke pratio disp_coke disp_pepsi, vce(robust)
pex ex8_9_robust
predict p, xb
gen var = p*(1-p)
reg coke pratio disp_coke disp_pepsi [aweight=1/var] if p > 0
pex ex8_9_omit
gen pcut = cond(p < .01, .01, p)
gen varcut = pcut*(1-pcut)
reg coke pratio disp_coke disp_pepsi [aweight=1/varcut]
pex ex8_9_trunc

* Example 8.10  HC1, HC2 and HC3
use "$poe/food", clear
foreach v in robust hc2 hc3 {
    reg food_exp income, vce(`v')
    pex ex8_10_`v'
}

* Appendix 8E  Monte Carlo (designs 1-3 of Table 8E.1, N = 100): sigma =
* 3 exp(1 + a2 x2)/eta, y = 5 + x2 + 0 x3 + sigma u. Each replication:
* OLS (usual and robust se), the BP statistic, FGLS with estimated
* h = exp(g2 x2 + g3 x3), and GLS with h = x2.
capture program drop hetone
program define hetone, rclass
    syntax [if] [in]
    marksample touse
    quietly {
        regress y x2 x3 if `touse'
        return scalar b2 = _b[x2]
        return scalar b2se = _se[x2]
        regress y x2 x3 if `touse', vce(robust)
        return scalar b2robse = _se[x2]
        tempvar e e2 le2 h0 h
        predict double `e' if `touse', resid
        gen double `e2' = `e'^2
        reg `e2' x2 x3 if `touse'
        return scalar bpnr2 = e(N)*e(r2)
        gen double `le2' = ln(`e2')
        reg `le2' x2 x3 if `touse'
        gen double `h0' = exp(_b[x2]*x2 + _b[x3]*x3)
        regress y x2 x3 [aweight=1/`h0'] if `touse'
        return scalar b2f = _b[x2]
        return scalar b2fse = _se[x2]
        regress y x2 x3 [aweight=1/`h0'] if `touse', vce(robust)
        return scalar b2frse = _se[x2]
        gen double `h' = x2
        regress y x2 x3 [aweight=1/`h'] if `touse'
        return scalar b2g = _b[x2]
        return scalar b2gse = _se[x2]
        regress y x2 x3 [aweight=1/`h'] if `touse', vce(robust)
        return scalar b2grse = _se[x2]
    }
end
local het1 "0 .3 .5"
local eta "2.7182818 6.938608 13.8982"
forvalues d = 1/3 {
    import delimited using "$poe/mc_ch08_design`d'.csv", clear asdouble
    gen double x2 = 1 + 4*a
    gen double x3 = 1 + 4*b
    gen double y = 5 + x2 + 3*exp(1 + `: word `d' of `het1''*x2)/`: word `d' of `eta''*u
    sort rep i
    mcrun hetone, reps(1000) n(100) stats(b2 b2se b2robse bpnr2 b2f b2fse b2frse b2g b2gse b2grse)
    gen bprej = chi2tail(2, bpnr2) < 0.05
    foreach v in b2 b2se b2robse bprej b2f b2fse b2frse b2g b2gse b2grse {
        summarize `v'
        file write pfile "ex8e_`d'_`v',mean," %21.0g (r(mean)) "," %21.0g (r(sd)) _n
    }
}
parity_close
