* Arel-Bundock, Model to Meaning (2026), Chapter 4 -- Stata reference run.
* Hypothesis tests on the coefficients of lm(outcome ~ agecat - 1).
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
parity_open ch04

m2muse thornton
regress outcome ibn.agecat, noconstant
pex sec4_1_ols
estimates store m

* 4.1.1 every coefficient against 0.5
forvalues j = 1/3 {
    lincom `j'.agecat - 0.5
    prow sec4_1_1_null05 h`j' r(estimate) r(se)
}

* 4.1.2 linear and non-linear hypotheses
lincom 3.agecat - 1.agecat
prow sec4_1_2_diff h1 r(estimate) r(se)
nlcom _b[3.agecat] / _b[1.agecat] - 1
prow sec4_1_2_ratio h1 r(b)[1,1] sqrt(r(V)[1,1])
nlcom (h1: _b[2.agecat]^2 * exp(_b[1.agecat])) (h2: _b[1.agecat] - _b[2.agecat] * _b[3.agecat] - 2), post
pex sec4_1_2_nl
estimates restore m
* difference ~ reference
lincom 2.agecat - 1.agecat
prow sec4_1_2_ref h1 r(estimate) r(se)
lincom 3.agecat - 1.agecat
prow sec4_1_2_ref h2 r(estimate) r(se)
* ratio ~ sequential
nlcom (h1: _b[2.agecat] / _b[1.agecat]) (h2: _b[3.agecat] / _b[2.agecat]), post
pex sec4_1_2_seqratio
estimates restore m

* 4.1.3 Holm (shown, not compared: the p-values are 0)
test (1.agecat = 0) (2.agecat = 0) (3.agecat = 0), mtest(holm)

* 4.2 b3 - b2
lincom 3.agecat - 2.agecat
prow sec4_2_diff h1 r(estimate) r(se)

parity_close
