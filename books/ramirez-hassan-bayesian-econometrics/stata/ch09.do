* Ramirez-Hassan, Introduction to Bayesian Econometrics, Chapter 9 (ch09.do).
clear all
do bh_setup.do
parity_open ch09
local mc mcmcsize(10000) burnin(2000) rseed(10101)

* 9.1 normal model: public capital
import delimited using "$app/8PublicCap.csv", clear asdouble case(preserve)
gen double lgsp = ln(gsp)
gen double lpcap = ln(pcap)
gen double lpc = ln(pc)
gen double lemp = ln(emp)
mixed lgsp lpcap lpc lemp unemp || id:, mle
pex ex9_1_ml
pnum ex9_1_ml_var var_cons exp(2*_b[lns1_1_1:_cons]) var_resid exp(2*_b[lnsig_e:_cons])
* Stata's bayes: mixed samples the fixed effects by adaptive MH (efficiency of
* _cons about 0.003 in 50,000 draws; its gibbs option is for regress and mvreg
* only), so the reference is a blocked Gibbs sampler in Mata (bh_gibbs.do): the
* fixed and random effects drawn jointly, then sigma2 ~ IG(0.0005 + N/2, .),
* var(U0) ~ IG(2.5 + 48/2, .); priors beta ~ N(0, 1e6 I). 10,000 draws after 2,000.
do bh_gibbs.do
set seed 10101
gen double one = 1
mata: mixgibbs("lgsp", "lpcap lpc lemp unemp one", "id", 1e6, 2.5, 2.5, 0.0005, 0.0005, 10000, 2000)
gwrite ex9_1 lpcap lpc lemp unemp _cons id:U0:sigma2 e.lgsp:sigma2

* 9.2 pooled logit (the book's starting values)
import delimited using "$app/9VisitDoc.csv", clear asdouble case(preserve)
logit DocVis Age Male Sport LogInc GoodHealth BadHealth
pex ex9_2_glm

* 9.3 Poisson panel (simulated)
import delimited using "$sim/poisson_panel.csv", clear asdouble
poisson y x1 x2 x3
pex ex9_3_glm
matrix V4 = 4*I(2)
bayes, prior({y:}, normal(0, 1)) prior({U:Sigma,m}, iwishart(2, 4, V4)) mcmcsize(50000) burnin(10000) rseed(10101): ///
    mepoisson y x1 x2 x3 || id: w1, covariance(unstructured)
pmcmc ex9_3, params({y:} {U:Sigma_1_1} {U:Sigma_2_1} {U:Sigma_2_2})

parity_close
