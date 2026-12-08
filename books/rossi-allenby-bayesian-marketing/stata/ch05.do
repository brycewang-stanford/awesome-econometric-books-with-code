* Bayesian Statistics and Marketing, Chapter 5 (hierarchical models) --
* Stata reference run. Run python bsm_data.py first (CSV copies).
clear all
do bsm_setup.do
parity_open ch05

* 5.1 margarine: choices, mean prices, demographic quantiles
import delimited using "$csv/margarine_choicePrice.csv", clear asdouble case(preserve)
ptab ex5_1_tab choice
foreach v of varlist PPk_Stk-PHse_Tub {
    quietly summarize `v', meanonly
    file write pfile "ex5_1_price,`v'," %21.0g (r(mean)) ",0" _n
}
import delimited using "$csv/margarine_demos.csv", clear asdouble case(preserve)
pq7 ex5_1_q Income-retired

* 5.4 bank: tables and demographic means
import delimited using "$csv/bank_demo.csv", clear asdouble case(preserve)
foreach v in age income {
    quietly summarize `v', meanonly
    file write pfile "ex5_4_demo,`v'," %21.0g (r(mean)) ",0" _n
}
import delimited using "$csv/bank_choiceAtt.csv", clear asdouble case(preserve)
ptab ex5_4_tab choice Med_FInt-Long_Grace

* 5.4 reduced rhierBinLogit (bayes: melogit, 14 fixed attributes, random
* Med_FInt and Low_FInt, D ~ IW(5, 5 I)) is not part of the reference run:
* 10,000 draws took ~15 minutes and mixed too slowly to compare (efficiency
* min .0018; posterior means 5-7 MCSE from StatsPAI's), and the ML fit
* (melogit, intmethod(laplace)) did not converge (100+ non-concave steps).
* See the README.

* 5.6 detailing: tables, pooled negative binomial (ML and MCMC)
import delimited using "$csv/detailing_demo.csv", clear asdouble case(preserve)
foreach v in generalphys specialist mean_samples {
    quietly summarize `v', meanonly
    file write pfile "ex5_6_demo,`v'," %21.0g (r(mean)) ",0" _n
}
import delimited using "$csv/detailing_counts.csv", clear asdouble case(preserve)
ptab ex5_6_tab scripts
nbreg scripts detailing lagged_scripts
pex ex5_6_mle
* Gamma(0.5, rate 0.1) on 1/alpha, as a log density of lnalpha
bayes, prior({scripts:}, normal(0, 100))                                       ///
    prior({lnalpha}, logdensity(-0.5*{lnalpha} - 0.1*exp(-{lnalpha})))         ///
    mcmcsize(10000) burnin(2500) rseed(66) dots(0):                            ///
    nbreg scripts detailing lagged_scripts
pmcmc ex5_6_bayes, params({scripts:})

* 5.7 customerSat: frequency tables
import delimited using "$csv/customerSat.csv", clear asdouble case(preserve)
ptab ex5_7_tab q1-q10

* 5.5 orangeJuice: quantiles; brand 1 per-store OLS; hierarchical model
import delimited using "$csv/orangeJuice_storedemo.csv", clear asdouble case(preserve)
pq7 ex5_5_qdemo STORE-CPWVOL5
import delimited using "$csv/orangeJuice_yx.csv", clear asdouble case(preserve)
pq7 ex5_5_q store-profit
keep if brand == 1
forvalues k = 1/11 {
    generate double lp`k' = ln(price`k')
}
local xs lp1 lp2 lp3 lp4 lp5 lp6 lp7 lp8 lp9 lp10 lp11 deal feat
quietly levelsof store, local(stores)
foreach s of local stores {
    quietly regress logmove `xs' if store == `s'
    foreach v of local xs {
        file write pfile "ex5_5_ols,s`s'_`v'," %21.0g (_b[`v']) "," %21.0g (_se[`v']) _n
    }
    file write pfile "ex5_5_ols,s`s'_cons," %21.0g (_b[_cons]) "," %21.0g (_se[_cons]) _n
}
* rhierLinearModel (bayes: mixed with all 14 coefficients random and a 14 x 14
* unstructured covariance) is not part of the reference run: it had not
* finished after 80 minutes. See the README.
parity_close
