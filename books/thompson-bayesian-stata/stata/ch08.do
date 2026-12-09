* Thompson, Bayesian Analysis with Stata, Chapter 8 (ch08.do).
clear all
do bas_setup.do
parity_open ch08

import delimited using "$csv/dudongs.csv", clear asdouble
rename y Y
nl (Y = {a} - {b}*{g}^x), initial(a 1 b 1 g 0.9)
pnum sec8_3_nls a _b[/a] b _b[/b] g _b[/g] se_a _se[/a] se_b _se[/b] se_g _se[/g]
pnum sec8_3_rss rss e(rss)

* the posterior: the book's priors, random-walk Metropolis
bayesmh Y = ({a} - {b}*{g}^x), likelihood(normal({sig2})) prior({a b}, normal(0, 1e6)) ///
    prior({g}, uniform(0.5, 1)) prior({sig2}, igamma(0.001, 0.001)) block({sig2}) ///
    initial({a} 2.6 {b} 1 {g} .9 {sig2} .01) rseed(8301) mcmcsize(100000) burnin(10000)
pmcmc sec8_3_bayes

parity_close
