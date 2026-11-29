* Microeconometrics Using Stata (2nd ed.), Chapter 11: hypothesis testing,
* multiple testing, size and power -- Stata reference run of mus211tests.do.
* Distribution-function examples, the graphs and the permutation test are
* left out. The size and power simulations use the draws of mus_data.py.
clear all
do mus_setup.do
parity_open ch11

* 11.3  Wald tests after Poisson
use "$mus/mus210mepsdocvisyoung", clear
qui keep if year02 == 1
poisson docvis private chronic female income, vce(robust) nolog
pex sec11_3_poisson
test female
psc sec11_3_female r(chi2)
test (female) (private + chronic = 1)
psc sec11_3_joint r(chi2)
test private chronic female income
psc sec11_3_overall r(chi2)
testnl _b[female]/_b[private] = 1
psc sec11_3_testnl r(chi2)
test female = private
psc sec11_3_eq r(chi2)
lincom private + chronic - 1
plc sec11_3_lincom
nlcom _b[female] / _b[private] - 1
pnl sec11_3_nlcom_ratio
lincom private, eform
plc sec11_3_lincom_eform
lincom private
plc sec11_3_lincom_private
nlcom exp(_b[private])
pnl sec11_3_nlcom_exp

* Confidence interval by inverting the test
tempname post
tempfile pv
postfile `post' b2 pvalue using `pv'
forvalues i = 1/1000 {
    scalar b2 = (`i' - 500)/250
    qui test _b[private] = b2
    post `post' (b2) (r(p))
}
postclose `post'
preserve
use `pv', clear
summarize b2 if pvalue > 0.05
psc sec11_3_ci_lo r(min)
psc sec11_3_ci_hi r(max)
restore

* 11.4  Likelihood-ratio tests: negative binomial
nbreg docvis private chronic female income, nolog
pex sec11_4_nbreg
estimates store unrestrict
qui nbreg docvis female income
estimates store restrict
lrtest unrestrict restrict
psc sec11_4_lr r(chi2)
qui nbreg docvis private chronic female income
test chronic private
psc sec11_4_wald r(chi2)
estimates store nb
qui poisson docvis private chronic female income
estimates store poiss
lrtest nb poiss, force
psc sec11_4_lr_alpha r(chi2)

* 11.6  Multiple testing: four age groups (first 500 observations)
use "$mus/mus210mepsdocvisyoung", clear
qui keep if year02 == 1
keep if _n <= 500
generate agegroup = round(age) - 2
forvalues i = 1/4 {
    qui poisson docvis private chronic female income if agegroup == `i', vce(robust)
    scalar p = 2*(1 - normal(abs(_b[private]/_se[private])))
    psc sec11_6_p`i' p
    psc sec11_6_bonf`i' min(1, p*4)
    psc sec11_6_sidak`i' 1 - (1 - p)^4
}
generate one = 1
qui poisson docvis i.agegroup#c.(one private chronic female income), noconstant vce(robust)
test ([docvis]1b.agegroup#c.private) ([docvis]2.agegroup#c.private = 0) ///
    ([docvis]3.agegroup#c.private = 0) ([docvis]4.agegroup#c.private = 0), mtest(s)
psc sec11_6_joint r(chi2)
matrix m = r(mtest)
forvalues i = 1/4 {
    psc sec11_6_mtest_sidak`i' m[`i', 4]
}
local k = 0
foreach var in docvis injury educ {
    local ++k
    qui regress `var' private chronic female income, vce(robust)
    scalar p = 2*ttail(e(df_r), abs(_b[income]/_se[income]))
    psc sec11_6_outcome_p`k' p
    psc sec11_6_outcome_bonf`k' min(1, p*3)
    psc sec11_6_outcome_sidak`k' 1 - (1 - p)^3
}

* 11.7  Size and power of the test of b = 2 (y = 1 + b x + chi2(1) - 1)
capture program drop sizeone
program define sizeone, rclass
    syntax [in]
    quietly {
        regress y a `in'
        test a = 2
        return scalar reject = r(p) < 0.05
    }
end
local k = 0
foreach b in 2 2.2 1.6 1.8 2.4 {
    local ++k
    import delimited using "$mus/mc_ch05_chi2.csv", clear asdouble
    sort rep i
    generate double y = 1 + `b'*a + b - 1
    mcrun sizeone, reps(1000) n(150) stats(reject)
    summarize reject
    psc sec11_7_power`k' r(mean)
}

* 11.8  Power of a one-sample t test with n = 12 (power onemean)
power onemean 2 2.2, alpha(0.05) n(12) sd(0.29202)
psc sec11_8_power r(power)
power onemean 2, alpha(0.05) power(0.80) n(12) sd(1.029)
psc sec11_8_mde r(delta)

parity_close
