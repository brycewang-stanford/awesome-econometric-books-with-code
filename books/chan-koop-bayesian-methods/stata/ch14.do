* Chan, Koop, Poirier and Tobias, Bayesian Econometric Methods (2nd ed.), Chapter 14 (ch14.do).
clear all
do ck_setup.do
parity_open ch14

* 14.2 probit posterior, simulated data, beta ~ N(0, 100)
ckload probit_sim
bayes, prior({d:}, normal(0, 100)) mcmcsize(20000) burnin(5000) rseed(142) : probit d x
pmcmc ex14_2

* 14.3 affairs: probit ML and posterior
ckload affairs
probit affair male ys_married kids religious ed happy
pex ex14_3_mle
bayes, prior({affair:}, normal(0, 100)) mcmcsize(20000) burnin(5000) rseed(143) : ///
    probit affair male ys_married kids religious ed happy
pmcmc ex14_3

* 14.5 ordered probit ML
ckload ordprob
oprobit y x
pall ex14_5_mle

* 14.9 two-limit tobit: ML and posterior (beta ~ N(0, 100), sigma2 ~ IG(3, 40))
ckload tobit
tobit weeks x1 x2 x3 x4, ll(0) ul(52)
pex ex14_9_mle
bayes, prior({weeks:}, normal(0, 100)) prior({sigma2}, igamma(3, 40)) ///
    mcmcsize(20000) burnin(5000) rseed(149) : tobit weeks x1 x2 x3 x4, ll(0) ul(52)
pmcmc ex14_9

* 14.14 stochastic frontier, exponential inefficiency
ckload stochfront
frontier y x1 x2, distribution(exponential)
pall ex14_14_mle

* 14.15 two-part model: probit for trade, regression for log volume
ckload trade
probit d
pex ex14_15_probit
regress lny if d == 1
pex ex14_15_ols

parity_close
