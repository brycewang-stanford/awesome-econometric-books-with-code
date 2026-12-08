* Chan, Koop, Poirier and Tobias, Bayesian Econometric Methods (2nd ed.), Chapter 16 (ch16.do).
clear all
do ck_setup.do
parity_open ch16

* 16.3 analytic marginal likelihood: beta | s2 ~ N(0, 4 s2 I), s2 ~ IG(3, .4): nu0 = 6, s02 = .8/6
ckload mlcalc
gen double one = 1
matrix b0 = (0 \ 0)
matrix V0 = 4 * I(2)
pconj ex16_3 y x one, b0(b0) vv0(V0) nu0(6) s02(`=0.8/6') names(x _cons)

* 16.6 growth regressions: OLS on all 41, then BMA (printed, not compared)
ckload growth
unab xs : prsc_enroll-lab_force
regress gdp_growth `xs'
pex ex16_6_ols
bmaregress gdp_growth `xs', gprior(bench) mprior(uniform) mcmcsize(50000) burnin(5000) rseed(16)

parity_close
