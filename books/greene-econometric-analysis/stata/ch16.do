* Greene, Econometric Analysis (8th ed.), Chapter 16 (ch16.do).
clear all
do gr_setup.do
parity_open ch16

grload F5.2

* 16.1 least squares and a diffuse prior
regress REALCONS REALDPI
pex sec16_1_ols
bayes, gibbs prior({REALCONS:REALDPI _cons}, normal(0, 1e6)) prior({sigma2}, igamma(0.01, 0.01)) ///
    rseed(12345) mcmcsize(10000) burnin(2500): regress REALCONS REALDPI
pmcmc sec16_1

* 16.2 an informative prior on the MPC
* Stata refuses gibbs with different priors on the coefficients: adaptive
* Metropolis-Hastings, with a longer chain
bayes, prior({REALCONS:REALDPI}, normal(0.9, 1e-4)) prior({REALCONS:_cons}, normal(0, 1e6)) ///
    prior({sigma2}, igamma(0.01, 0.01)) rseed(12345) mcmcsize(50000) burnin(5000): regress REALCONS REALDPI
pmcmc sec16_2

parity_close
