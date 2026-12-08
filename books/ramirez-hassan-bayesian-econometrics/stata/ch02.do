* Ramirez-Hassan, Introduction to Bayesian Econometrics, Chapter 2 (ch02.do).
clear all
do bh_setup.do
parity_open ch02

* 2.4 binomial and negative binomial stopping rules
pnum ex2_4 binomial binomialtail(12,9,.5) negbin 1-nbinomial(3,8,.5)

* 2.6 t interval and P(mu > 103)
local se = sqrt(10/50)
pnum ex2_6 lo 102-invttail(49,.025)*`se' hi 102+invttail(49,.025)*`se' p_gt103 ttail(49,(103-102)/`se')

parity_close
