* Arel-Bundock, Model to Meaning (2026), Chapter 11 -- Stata reference run.
* Ordered probit of the number of affairs; predictions and comparisons with
* margins, one outcome level at a time.
version 18
clear all
set more off
adopath + "../../../tools/stata"
adopath + "."
parity_open ch11

m2muse affairs
oprobit affairs i.children i.gender yearsmarried
pall sec11_1_oprobit
estimates store m

* 11.1 predictions: a woman with children, married ten years; averages
forvalues k = 1/6 {
    margins, at(children = 2 yearsmarried = 10 gender = 2) predict(outcome(#`k'))
    prow sec11_1_grid r`k' r(b)[1,1] sqrt(r(V)[1,1])
}
forvalues k = 1/6 {
    margins, predict(outcome(#`k'))
    prow sec11_1_avg r`k' r(b)[1,1] sqrt(r(V)[1,1])
}
forvalues c = 1/2 {
    forvalues k = 1/6 {
        margins, over(children) predict(outcome(#`k'))
        local r = 6 * (`c' - 1) + `k'
        prow sec11_1_by_children r`r' r(b)[1,`c'] sqrt(r(V)[`c',`c'])
    }
}
* Pr(0) and Pr(>0) by children
margins, over(children) predict(outcome(#1))
matrix b0 = r(b)
matrix V0 = r(V)
margins, over(children) expression(1 - predict(outcome(#1)))
matrix b1 = r(b)
matrix V1 = r(V)
prow sec11_1_collapse r1 b0[1,1] sqrt(V0[1,1])
prow sec11_1_collapse r2 b1[1,1] sqrt(V1[1,1])
prow sec11_1_collapse r3 b0[1,2] sqrt(V0[2,2])
prow sec11_1_collapse r4 b1[1,2] sqrt(V1[2,2])

* 11.2 five more years of marriage; women against men
forvalues k = 1/6 {
    margins, at(yearsmarried = generate(yearsmarried)) at(yearsmarried = generate(yearsmarried + 5)) ///
        predict(outcome(#`k')) post
    lincom _b[2._at] - _b[1._at]
    prow sec11_2_years5 r`k' r(estimate) r(se)
    estimates restore m
}
forvalues k = 1/6 {
    margins, dydx(gender) predict(outcome(#`k'))
    prow sec11_2_gender r`k' r(b)[1,2] sqrt(r(V)[2,2])
}

parity_close
