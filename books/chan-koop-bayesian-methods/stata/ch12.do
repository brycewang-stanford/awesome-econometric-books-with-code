* Chan, Koop, Poirier and Tobias, Bayesian Econometric Methods (2nd ed.), Chapter 12 (ch12.do).
clear all
do ck_setup.do
parity_open ch12

* 12.13 house prices: OLS, then Gibbs under the independent Normal-Gamma prior (homoskedastic)
ckload hprice
regress price lot_siz bed bath stor
pex ex12_13_ols
matrix B0 = (10 \ 5000 \ 10000 \ 10000 \ 0)
matrix V0 = diag((25, 2500^2, 5000^2, 10000^2, 10000^2))
bayes, gibbs prior({price:}, mvnormal(5, B0, V0)) prior({sigma2}, igamma(2.5, `=2.5/4e-8')) ///
    mcmcsize(20000) burnin(2000) rseed(1213) : regress price lot_siz bed bath stor
pmcmc ex12_13_hom

* 12.15-12.16 regression with AR(1) and MA(1) errors, ML (OPG s.e., the default), converged tightly
ckload yankees
tsset Year
foreach m in ar ma {
    local id = cond("`m'" == "ar", "ex12_15_mle", "ex12_16_mle")
    arima PCT OBP SLG ERA, `m'(1) technique(nr) nrtolerance(1e-10) tolerance(1e-12) ltolerance(1e-14) vce(opg)
    matrix R = (_b[OBP], _se[OBP] \ _b[SLG], _se[SLG] \ _b[ERA], _se[ERA] \ ///
                _b[ARMA:L.`m'], _se[ARMA:L.`m'] \ _b[sigma:_cons]^2, 2 * _b[sigma:_cons] * _se[sigma:_cons] \ ///
                _b[PCT:_cons], _se[PCT:_cons])
    pmat `id' R OBP SLG ERA `m'1 sigma2 _cons, n(`=e(N)')
}

* 12.17 Cobb-Douglas, OLS
ckload prodfun
regress ly ll lk
pex ex12_17_ols

* 12.18 SUR by Gibbs: beta ~ N(0, 1000), Sigma ~ IW(3, .02 I)
ckload sur
matrix S0 = 0.02 * I(2)
bayesmh (y1 x1) (y2 x2), likelihood(mvnormal({Sigma,m})) prior({y1:} {y2:}, normal(0, 1000)) ///
    prior({Sigma,m}, iwishart(2, 3, S0)) block({y1:}) block({y2:}) block({Sigma,m}, gibbs) ///
    mcmcsize(50000) burnin(5000) rseed(1218)
pmcmc ex12_18

parity_close
