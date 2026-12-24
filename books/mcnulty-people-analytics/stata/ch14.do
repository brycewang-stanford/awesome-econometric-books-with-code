* McNulty, Handbook of Regression Modeling in People Analytics, Chapter 14 (ch14.do).
* Bayesian fits on the NumPy subsamples of hrpa_data.DRAWS; N(0, 10000) priors
* on every coefficient; the other priors written to match StatsPAI's.
clear all
do hrpa_setup.do
do hrpa_mcmc.do
parity_open ch14

import delimited using "$csv/salespeople100.csv", clear asdouble case(preserve)
logit promoted sales customer_rate performance
pex ex14_1_mle
bayes, rseed(123) prior({promoted:}, normal(0, 10000)): logit promoted sales customer_rate performance
pmcmc ex14_1

import delimited using "$csv/soccer100.csv", clear asdouble case(preserve)
gen byte disc = cond(discipline == "None", 0, cond(discipline == "Yellow", 1, 2))
foreach v in position result country {
    encode `v', gen(`v'_f)
}
ologit disc i.position_f i.result_f i.country_f n_yellow_25 n_red_25 level
pex ex14_3_mle
pex ex14_3_mle_cut, eq(/)
* StatsPAI: -cut1 ~ N(0, 10000) and log(cut2 - cut1) ~ N(0, 10000).
* bayes: ologit mixes poorly here (efficiency 0.002 with blocks and 50,000 draws), so it
* is not the reference:
*   bayes, prior({disc:}, normal(0, 10000)) prior({cut1}, normal(0, 10000))
*     prior({cut2}, logdensity(-ln({cut2}-{cut1}) - 0.5*(ln({cut2}-{cut1}))^2/10000))
*     block({disc:}) block({cut1 cut2}) mcmcsize(50000) burnin(10000): ologit ...
* hrpa_mcmc.do samples the same posterior by independence Metropolis-Hastings
set seed 123
gen byte disc1 = disc + 1
local xd
foreach d in 2.position_f 3.position_f 2.result_f 3.result_f 2.country_f {
    local nm = "d" + subinstr("`d'", ".", "_", .)
    gen byte `nm' = `d'
    local xd `xd' `nm'
}
ologit disc1 `xd' n_yellow_25 n_red_25 level
matrix bml = e(b)
matrix Vml = e(V)
mata: ordbayes("disc1", "`xd' n_yellow_25 n_red_25 level", 2, 10000, 10000, 50000, 1000)
gwrite ex14_3 2.position_f 3.position_f 2.result_f 3.result_f 2.country_f n_yellow_25 n_red_25 level cut1 cut2

import delimited using "$csv/absent100.csv", clear asdouble case(preserve)
local x tenure is_manager performance_rating
poisson days_absent `x'
pex ex14_5_mle
bayes, rseed(123) prior({days_absent:}, normal(0, 10000)): poisson days_absent `x'
pmcmc ex14_5
nbreg days_absent `x'
pex ex14_6_mle
* StatsPAI: 1/alpha ~ Gamma(shape 0.5, rate 0.1)
bayes, rseed(123) prior({days_absent:}, normal(0, 10000))                     ///
    prior({lnalpha}, logdensity(-0.5*{lnalpha} - 0.1*exp(-{lnalpha})))        ///
    : nbreg days_absent `x'
pmcmc ex14_6, params({days_absent:})
pmcmc ex14_6_alpha, params((alpha: exp({lnalpha})))

import delimited using "$csv/speed1000.csv", clear asdouble case(preserve)
* StatsPAI: var ~ inverse-Wishart(2, 0.02) = IG(1, 0.01).
* The chain of bayes: melogit for var_U0 does not converge here: it settles near 0.04
* (efficiency 0.004, also when started at 3), while the ML estimate is 3.24 (melogit).
* The variance is therefore sampled in hrpa_mcmc.do, with the same priors.
bayes, rseed(123) prior({dec:}, normal(0, 10000)) prior({var_U0}, igamma(1, 0.01)) ///
    : melogit dec agediff samerace attr intel prob || iid:
pmcmc ex14_7, params({dec:})
bayesstats summary {var_U0}
set seed 123
sort iid, stable
gen double one = 1
melogit dec agediff samerace attr intel prob || iid:, intpoints(30)
matrix bml = e(b)
matrix Vml = e(V)
mata: ribayes("dec", "agediff samerace attr intel prob one", "iid", 10000, 1, 0.01, 20000, 1000)
matrix GB = GB[1, 7]
matrix GSE = GSE[1, 7]
gwrite ex14_7_var var_U0

parity_close
