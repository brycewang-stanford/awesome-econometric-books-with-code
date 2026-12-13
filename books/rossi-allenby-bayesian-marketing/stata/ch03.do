* Bayesian Statistics and Marketing, Chapter 3 (cheese, margarine, simulated
* probit and SUR) -- Stata reference run. Run python bsm_data.py and
* python ch03_linear_models.py first (CSV copies and the simulated data).
clear all
do bsm_setup.do
parity_open ch03

* 3.1 quantiles of VOLUME, DISP, PRICE (type 7)
import delimited using "$csv/cheese.csv", clear asdouble case(preserve)
pq7 ex3_1_q VOLUME DISP PRICE
generate double lvol = ln(VOLUME)
generate double lprice = ln(PRICE)

* 3.2 OLS for each retailer (numbered in sorted order of the names); DISP is
* dropped where it does not vary within the retailer, as in cheese.Rd
egen rid = group(RETAILER)
quietly summarize rid
local R = r(max)
local nodisp 0
forvalues i = 1/`R' {
    quietly summarize DISP if rid == `i'
    if r(sd) == 0 {
        local ++nodisp
        quietly regress lvol lprice if rid == `i'
        local xs lprice
    }
    else {
        quietly regress lvol DISP lprice if rid == `i'
        local xs DISP lprice
    }
    foreach v of local xs {
        file write pfile "ex3_2,r`i'_`v'," %21.0g (_b[`v']) "," %21.0g (_se[`v']) _n
    }
    file write pfile "ex3_2,r`i'_cons," %21.0g (_b[_cons]) "," %21.0g (_se[_cons]) _n
}
psc ex3_2_nodisp `nodisp'

* 3.3 hierarchical linear model with a common error variance; V_beta ~
* IW(6, 6 I) as in bayesm, N(0, 100) on the fixed effects. Stata samples
* the fixed and the random effects in separate Gibbs blocks, and the chain of
* the price coefficient mixes slowly (10,000 draws gave an MCSE of 0.013
* against 0.001 for StatsPAI, which integrates the random effects out of the
* fixed-effect draw): keep every 5th of 50,000 draws.
quietly summarize lvol
local ssq = r(Var)
matrix S3 = 6 * I(3)
bayes, prior({lvol:}, normal(0, 100))                               ///
    prior({e.lvol:sigma2}, igamma(1.5, `=1.5*`ssq''))               ///
    prior({U:Sigma,m}, iwishart(3, 6, S3))                          ///
    mcmcsize(10000) thinning(5) burnin(5000) rseed(66) dots(0):     ///
    mixed lvol DISP lprice || RETAILER: DISP lprice, covariance(unstructured)
pmcmc ex3_3, params({lvol:} (sigma2: {e.lvol:sigma2})               ///
    (var_cons: {U:Sigma_1_1}) (var_DISP: {U:Sigma_2_2})             ///
    (var_lprice: {U:Sigma_3_3}) (cov_cons_DISP: {U:Sigma_2_1})      ///
    (cov_cons_lprice: {U:Sigma_3_1}) (cov_DISP_lprice: {U:Sigma_3_2}))

* 3.4 MNL MLE on the margarine data: createX(base = 1) in long format
import delimited using "$csv/margarine_demos.csv", clear asdouble case(preserve)
tempfile demos
save `demos'
import delimited using "$csv/margarine_choicePrice.csv", clear asdouble case(preserve)
merge m:1 hhid using `demos', keep(match) nogenerate
generate long obs = _n
local k 0
foreach v of varlist PPk_Stk-PHse_Tub {
    local ++k
    rename `v' price`k'
}
keep obs choice Income Fam_Size price*
reshape long price, i(obs) j(alt)
generate byte chosen = choice == alt
forvalues k = 2/10 {
    generate double a`k' = alt == `k'
}
forvalues k = 2/10 {
    generate double inc_a`k' = a`k' * Income
}
forvalues k = 2/10 {
    generate double fs_a`k' = a`k' * Fam_Size
}
clogit chosen price a2-a10 inc_a2-inc_a10 fs_a2-fs_a10, group(obs)
pex ex3_4_mle
* 3.4 the Bayesian MNL (rmnlIndepMetrop) is not compared: bayes: clogit with
* the 28 coefficients in one block did not converge in 200,000 draws (means up
* to one posterior s.d. from the MLE, efficiency 0.001), and a blocked sampler
* (price; each alternative's three coefficients) ran at about 0.1 s per draw.

* 3.5 binary probit (simulated in Python), prior N(0, 100)
import delimited using "$csv/sim_ch03_probit.csv", clear asdouble case(preserve)
bayes, prior({y:}, normal(0, 100)) mcmcsize(20000) burnin(5000) rseed(66) dots(0): ///
    probit y x1 x2
pmcmc ex3_5

* 3.6 SUR (simulated in Python): N(0, 100) and Sigma ~ IW(5, 5 I)
import delimited using "$csv/sim_ch03_sur.csv", clear asdouble case(preserve)
matrix S2 = 5 * I(2)
bayesmh (y1 x1) (y2 x2 x3), likelihood(mvnormal({Sigma,m}))        ///
    prior({y1:} {y2:}, normal(0, 100))                              ///
    prior({Sigma,m}, iwishart(2, 5, S2))                            ///
    block({y1:}) block({y2:}) block({Sigma,m}, gibbs)               ///
    mcmcsize(20000) burnin(5000) rseed(66) dots(0)
pmcmc ex3_6, params({y1:} {y2:} (var_y1: {Sigma_1_1})               ///
    (var_y2: {Sigma_2_2}) (cov_y1_y2: {Sigma_2_1}))
parity_close
