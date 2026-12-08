* Bayesian Statistics and Marketing, Chapter 2 (runireg) -- Stata reference run.
* The conjugate posterior in closed form (Mata), and once more by bayesmh
* under the same prior. Run python bsm_data.py and python ch02_regression.py
* first (CSV copies and the simulated data).
clear all
do bsm_setup.do
parity_open ch02

capture program drop conjpost
program define conjpost, rclass
    * conjpost <y> <x...>: bayesm runireg default prior; matrices post (b, sd),
    * scalars sig2mean, sig2sd, lml
    gettoken y xs : 0
    tempvar one
    quietly generate double `one' = 1
    mata: bsm_conj("`y'", "`xs' `one'")
end
mata:
void bsm_conj(string scalar yv, string scalar xv)
{
    real colvector y, bb
    real matrix X, A, M, Bn
    real scalar n, k, nu, ssq, s1, nu1, a, b, lml
    y = st_data(., yv); X = st_data(., xv)
    n = rows(y); k = cols(X); nu = 3
    ssq = variance(y)
    A = 0.01 * I(k)
    M = X'X + A; Bn = invsym(M)
    bb = Bn * (X'y)
    s1 = nu * ssq + y'y - bb' * M * bb
    nu1 = nu + n
    st_matrix("post", (bb, sqrt(s1 / (nu1 - 2) * diagonal(Bn))))
    a = nu1 / 2; b = s1 / 2
    st_numscalar("sig2mean", b / (a - 1))
    st_numscalar("sig2sd", b / ((a - 1) * sqrt(a - 2)))
    lml = -n / 2 * ln(pi()) + 0.5 * ln(det(A)) - 0.5 * ln(det(M)) + lngamma(nu1 / 2) ///
        - lngamma(nu / 2) + nu / 2 * ln(nu * ssq) - nu1 / 2 * ln(s1)
    st_numscalar("lml", lml)
}
end

import delimited using "$csv/cheese.csv", clear asdouble case(preserve)
generate double lvol = ln(VOLUME)
generate double price = PRICE
generate double disp = DISP

* 2.1 correlations
quietly correlate VOLUME price disp
matrix C = r(C)
pnum ex2_1_cor vol_price C[2,1] vol_disp C[3,1] price_disp C[3,2]

* 2.2 closed-form posterior
conjpost lvol price disp
matrix rownames post = price disp _cons
pmat ex2_2 post, n(_N)
file write pfile "ex2_2_sig2,mean," %21.0g (sig2mean) "," %21.0g (sig2sd) _n
psc ex2_2_lml lml

* 2.2 the same posterior by MCMC
quietly summarize lvol
local ssq = r(Var)
bayesmh lvol price disp, likelihood(normal({sigma2}))              ///
    prior({lvol:}, normal(0, 100*{sigma2}))                         ///
    prior({sigma2}, igamma(1.5, `=1.5*`ssq''))                      ///
    block({sigma2}) mcmcsize(20000) burnin(5000) rseed(66) dots(0)
pmcmc ex2_2_mcmc

* 2.3 runireg on simulated data
import delimited using "$csv/sim_ch02.csv", clear asdouble case(preserve)
conjpost y x
matrix rownames post = x _cons
pmat ex2_3_sim post, n(_N)
file write pfile "ex2_3_sim_sig2,mean," %21.0g (sig2mean) "," %21.0g (sig2sd) _n

parity_close
