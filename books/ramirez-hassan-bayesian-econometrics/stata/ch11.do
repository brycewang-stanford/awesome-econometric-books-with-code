* Ramirez-Hassan, Introduction to Bayesian Econometrics, Chapter 11 (ch11.do).
clear all
do bh_setup.do
parity_open ch11

* 11.1 two-class finite mixture of regressions (ML)
import delimited using "$app/MarijuanaColombia.csv", clear asdouble case(preserve)
fmm 2, emopts(iterate(200)): regress LogMarijuana LogPriceMarijuana LogPriceCocaine LogPriceCrack YearsEducation Age Age2 Dealer Female PhysicalHealthGood MentalHealthGood
pall ex11_1_fmm

* 11.2 cubic B-spline regression in age (basis built in Python, bhfit.spline_design)
import delimited using "$sim/spline.csv", clear asdouble case(preserve)
local z LogPriceMarijuana LogPriceCocaine LogPriceCrack YearsEducation Dealer Female PhysicalHealthGood MentalHealthGood
regress LogMarijuana bs1-bs22 `z'
pex ex11_2_ols
bayes, gibbs prior({LogMarijuana:}, normal(0, 1000)) prior({sigma2}, igamma(0.0005, 0.0005)) mcmcsize(10000) burnin(2000) rseed(10101): regress LogMarijuana bs1-bs22 `z'
pmcmc ex11_2

parity_close
