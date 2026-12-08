* Chan, Koop, Poirier and Tobias, Bayesian Econometric Methods (2nd ed.), Chapter 13 (ch13.do).
clear all
do ck_setup.do
parity_open ch13

* 13.4 rats: ML, then Gibbs with the priors of rats_gibbs.m
ckload rats
mixed w day || rat: day, covariance(unstructured) mle
pex ex13_4_ml
* Stata orders the random effects intercept first ({U0}), then the slope ({U1})
matrix S0 = 5 * diag((10^2, 0.5^2))
bayes, prior({w:day}, normal(15, 100)) prior({w:_cons}, normal(100, 1600)) ///
    prior({e.w:sigma2}, igamma(3, 40)) prior({U:Sigma,m}, iwishart(2, 5, S0)) ///
    mcmcsize(50000) burnin(5000) rseed(13) : mixed w day || rat: day, covariance(unstructured)
pmcmc ex13_4

parity_close
