* Hardin and Hilbe (2018), Chapter 20 -- Bayesian GLMs (bayes.do).
* Priors as in the book where StatsPAI has them; the flat priors of the
* bayesmh fits become normal(0, 10000) (StatsPAI takes normal priors).
clear all
do hh_setup.do
parity_open ch20

use "$hh/rwm1984", clear
quietly summarize docvis, meanonly
generate double cdoc = docvis - r(mean)
quietly summarize age, meanonly
generate double cage = age - r(mean)
glm outwork female kids cdoc cage, family(binomial) link(logit) nolog $tight
pglm ex20_2_glm
bayesmh outwork female kids cdoc cage, likelihood(logit) prior({outwork:}, normal(0,10000)) rseed(2017)
pmcmc ex20_2_logit
bayesmh outwork female kids cdoc cage, likelihood(probit) prior({outwork:}, normal(0,10000)) rseed(23840)
pmcmc ex20_3_probit
glm outwork female kids cdoc cage, family(binomial) link(probit) nolog $tight
pglm ex20_3_glm

use "$hh/titanicgrp", clear
bayesmh survive i.age i.sex i.class, likelihood(binlogit(cases)) prior({survive:}, normal(0,10000)) rseed(39422)
pmcmc ex20_4_binlogit
glm survive i.age i.sex i.class, family(binomial cases) nolog $tight
pglm ex20_4_glm, noll

parity_close
