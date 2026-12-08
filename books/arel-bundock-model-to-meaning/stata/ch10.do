* Arel-Bundock, Model to Meaning (2026), Chapter 10 -- Stata reference run.
* Interactions and polynomials: margins after logits and linear models of
* the book's simulated data sets.
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
parity_open ch10

* 10.1.1 categorical-by-categorical
m2muse interaction_01
logit Y i.M i.X i.X#i.M
pex sec10_1_1_logit
estimates store m
margins, over(X M) post
pex sec10_1_1_cells
estimates restore m
margins, dydx(X)
prow sec10_1_1_ame r1 r(b)[1,2] sqrt(r(V)[2,2])
margins, dydx(X) over(M) post
pex sec10_1_1_by_m, eq(1.X)
lincom _b[1.X:3.M] - _b[1.X:1.M]
prow sec10_1_1_test r1 r(estimate) r(se)

* 10.1.2 categorical-by-continuous
m2muse interaction_02
logit Y i.X c.M i.X#c.M
pex sec10_1_2_logit
estimates store m
fivenum M
local at
forvalues x = 0/1 {
    forvalues j = 1/5 {
        local at `at' at(X = `x' M = `=r(f`j')')
    }
}
margins, `at' post
pex sec10_1_2_grid
estimates restore m
margins, dydx(X)
prow sec10_1_2_ame r1 r(b)[1,2] sqrt(r(V)[2,2])
summarize M
margins, dydx(X) at(M = (`r(min)' `r(max)')) post
pex sec10_1_2_range, eq(1.X)
lincom _b[1.X:2._at] - _b[1.X:1._at]
prow sec10_1_2_test r1 r(estimate) r(se)

* 10.1.3 continuous-by-continuous
m2muse interaction_03
logit Y c.X c.M c.X#c.M
pex sec10_1_3_logit
estimates store m
margins, at(X = -2 M = -1) at(X = -2 M = 0) at(X = -2 M = 1) ///
         at(X = 2 M = -1) at(X = 2 M = 0) at(X = 2 M = 1) post
pex sec10_1_3_grid
estimates restore m
margins, dydx(X)
prow sec10_1_3_ame r1 r(b)[1,1] sqrt(r(V)[1,1])
summarize X
local xm = r(mean)
fivenum M
local at
forvalues j = 1/5 {
    local at `at' at(X = `xm' M = `=r(f`j')')
}
margins, dydx(X) `at' post
pex sec10_1_3_fivenum
estimates restore m
summarize M
margins, dydx(X) at(X = `xm' M = (`r(min)' `r(max)')) post
pex sec10_1_3_range
lincom _b[2._at] - _b[1._at]
prow sec10_1_3_test r1 r(estimate) r(se)

* 10.1.4 multiple interactions
m2muse interaction_04
logit Y i.X i.M1 i.X#i.M1 i.M2 i.X#i.M2 i.M1#i.M2 i.X#i.M1#i.M2
pex sec10_1_4_logit
estimates store m
margins, at(X = 0 M1 = 0 M2 = 0) post
prow sec10_1_4_cell r1 _b[_cons] _se[_cons]
estimates restore m
margins, dydx(X)
prow sec10_1_4_ame r1 r(b)[1,2] sqrt(r(V)[2,2])
margins, dydx(X) over(M1) post
pex sec10_1_4_by_m1, eq(1.X)
lincom _b[1.X:1.M1] - _b[1.X:0.M1]
prow sec10_1_4_test_m1 r1 r(estimate) r(se)
estimates restore m
margins, dydx(X) over(M2 M1) post
pex sec10_1_4_by_m2m1, eq(1.X)
lincom _b[1.X:0.M2#1.M1] - _b[1.X:0.M2#0.M1]
prow sec10_1_4_tests r1 r(estimate) r(se)
lincom _b[1.X:1.M2#1.M1] - _b[1.X:1.M2#0.M1]
prow sec10_1_4_tests r2 r(estimate) r(se)
lincom (_b[1.X:0.M2#1.M1] - _b[1.X:0.M2#0.M1]) - (_b[1.X:1.M2#1.M1] - _b[1.X:1.M2#0.M1])
prow sec10_1_4_tests r3 r(estimate) r(se)

* 10.2 polynomials
m2muse polynomial_01
regress Y c.X c.X#c.X c.X#c.X#c.X
pex sec10_2_cubic
margins, dydx(X) at(X = (-2 0 2)) post
pex sec10_2_slopes

m2muse polynomial_02
regress Y c.M c.X c.X#c.X c.X#c.X#c.X c.M#c.X c.M#c.X#c.X c.M#c.X#c.X#c.X
pex sec10_2_cubic_m
fivenum X
local at
forvalues m = 0/1 {
    forvalues j = 1/5 {
        local at `at' at(M = `m' X = `=r(f`j')')
    }
}
margins, dydx(X) `at' post
pex sec10_2_slopes_m

parity_close
