* Microeconometrics Using Stata (2nd ed.), Chapter 13: nonlinear regression
* methods -- Stata reference run of mus213nonlin.do. The bootstrap is left
* out.
clear all
do mus_setup.do
parity_open ch13

use "$mus/mus210mepsdocvisyoung", clear
keep if year02 == 1
psum sec13_2_summ docvis private chronic female income

* 13.2-13.4  Poisson, NLS, GLM, GMM
poisson docvis private chronic female income, vce(robust)
pex sec13_2_poisson
mlexp (-exp({xb: private chronic female income _cons}) + docvis*{xb:} - lnfactorial(docvis)), vce(robust)
pex sec13_3_mlexp
nl (docvis = exp({private}*private + {chronic}*chronic + {female}*female + {income}*income + {intercept}))
pall sec13_3_nl
nl (docvis = exp({xb: private chronic female income} + {intercept})), vce(robust) nolog
pall sec13_3_nl_rob
glm docvis private chronic female income, family(poisson) link(log) vce(robust) nolog
pex sec13_4_glm
gmm (docvis - exp({xb:private chronic female income _cons})), ///
    instruments(firmsize chronic female income) onestep nolog
pall sec13_4_gmm

* Control function: three equations estimated jointly by GMM
use "$mus/mus207mepspresdrugs", clear
global y1 ldrugexp
global y2 hi_empunion
global x2list totchr age female blhisp linc
global xlist ssiratio $x2list
global zlist $y2 $x2list
gmm (eq1: ($y2 - {zpi:ssiratio $x2list _cons}))                        ///
    (eq2: ($y1 - {xb:$zlist _cons} - {gamma}*($y2 - {zpi:})))          ///
    (eq3: (($y2 - {zpi:}) * ($y1 - {xb:} - {gamma}*($y2 - {zpi:})))),  ///
    instruments(eq1: $xlist) instruments(eq2: $zlist)                  ///
    instruments(eq3: ) onestep winitial(unadjusted, independent) nolog
pall sec13_4_cf

* 13.5  Variance estimators
use "$mus/mus210mepsdocvisyoung", clear
keep if year02 == 1
qui poisson docvis private chronic female income
pex sec13_5_oim
qui poisson docvis private chronic female income, vce(opg)
pex sec13_5_opg
qui poisson docvis private chronic female income, vce(robust)
pex sec13_5_robust
qui poisson docvis private chronic female income, vce(cluster age)
pex sec13_5_cluster

* 13.6  Predictions
qui poisson docvis private chronic female income, vce(robust)
predict double muhat if e(sample), n
predictnl double muhat2 = exp(_b[private]*private + _b[chronic]*chronic + _b[female]*female ///
    + _b[income]*income + _b[_cons]), se(semuhat2)
psum sec13_6_pred docvis muhat muhat2 semuhat2
predict double resid, score
psum sec13_6_resid resid
use "$mus/mus210mepsdocvisyoung", clear
qui poisson docvis private chronic female income if year02 == 1, vce(robust)
keep if year01 == 1
predict double muhatyear01, n
psum sec13_6_year01 docvis muhatyear01
use "$mus/mus210mepsdocvisyoung", clear
keep if year02 == 1
qui poisson docvis private chronic female income, vce(robust)
preserve
replace private = 1
predict double muhatpeq1, n
psum sec13_6_peq1 muhatpeq1
restore
nlcom exp(_b[_cons] + _b[private]*1 + _b[chronic]*0 + _b[female]*1 + _b[income]*10)
pnl sec13_6_nlcom
lincom _cons + private*1 + chronic*0 + female*1 + income*10, eform
plc sec13_6_lincom_eform

* 13.7  Predictive margins and marginal effects
qui poisson docvis private chronic female income, vce(robust)
margins
pmg sec13_7_margins
margins, at(private=1)
pmg sec13_7_at_private
margins, at(private=1 chronic=0 female=1 income=10)
pmg sec13_7_at_values
qui poisson docvis i.private chronic female income, vce(robust)
margins private
pmg sec13_7_margins_private
qui poisson docvis i.private i.chronic i.female income, vce(robust)
margins, dydx(*)
pmg sec13_7_ame_fv
qui poisson docvis private chronic female income, vce(robust)
margins, dydx(*)
pmg sec13_7_ame
qui poisson docvis i.private i.chronic i.female income, vce(robust)
margins, dydx(*) atmeans
pmg sec13_7_mem_fv
qui poisson docvis i.private i.chronic i.female income, vce(robust)
margins, dydx(*) at(private=1 chronic=0 female=1 income=10) noatlegend
pmg sec13_7_mer_fv
qui poisson docvis i.private i.chronic i.female income, vce(robust)
margins, dydx(*) vce(unconditional)
pmg sec13_7_ame_fv_unc

* Finite differences by hand
qui poisson docvis private chronic female income, vce(robust)
preserve
predict double mu0, n
qui replace income = income + 0.01
predict double mu1, n
generate double memanual = (mu1 - mu0)/0.01
psum sec13_7_memanual memanual
restore
preserve
predict double mu0, n
foreach var in private chronic female income {
    qui summarize `var'
    scalar delta = r(sd)/1000
    qui generate double orig = `var'
    qui recast double `var'
    qui replace `var' = `var' + delta
    predict double mu1, n
    qui generate double me_`var' = (mu1 - mu0)/delta
    qui replace `var' = orig
    drop mu1 orig
}
psum sec13_7_mefd me_private me_chronic me_female me_income
restore

* Polynomials and interactions
generate double inc2 = income^2
generate double inc3 = income^3
qui poisson docvis private chronic female income inc2 inc3, vce(robust)
predict double muhatp, n
generate double me_income = muhatp*(_b[income] + 2*_b[inc2]*income + 3*_b[inc3]*inc2)
psum sec13_7_poly_me me_income
qui poisson docvis private chronic female c.income c.income#c.income c.income#c.income#c.income, vce(robust)
margins, dydx(income)
pmg sec13_7_poly_margins
poisson docvis private chronic i.female c.income i.female#c.income, vce(robust) nolog
pex sec13_7_inter
margins, dydx(female income)
pmg sec13_7_inter_margins

* Elasticities at the means
qui poisson docvis private chronic female income, vce(robust)
margins, dydx(income) atmeans noatlegend
pmg sec13_7_dydx_mean
margins, eyex(income) atmeans noatlegend
pmg sec13_7_eyex_mean
margins, eydx(income) atmeans noatlegend
pmg sec13_7_eydx_mean
margins, dyex(income) atmeans noatlegend
pmg sec13_7_dyex_mean

* 13.8  Diagnostics
qui poisson docvis private chronic female income, vce(robust)
psc sec13_8_pseudor2 1 - e(ll)/e(ll_0)
estat ic
matrix S = r(S)
psc sec13_8_aic S[1,5]
psc sec13_8_bic S[1,6]
qui glm docvis private chronic female income, family(poisson) vce(robust)
predict double mu, mu
generate double uraw = docvis - mu
psum sec13_8_uraw uraw
predict double upearson, pearson
predict double udeviance, deviance
predict double uanscombe, anscombe
psum sec13_8_uother upearson udeviance uanscombe

parity_close
