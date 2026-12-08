* McNulty, Handbook of Regression Modeling in People Analytics, Chapter 13 (ch13.do).
* Coefficients with different priors cannot share a Gibbs block in Stata, so
* the informative-prior fits use the default MH sampler (20,000 draws).
* Bayesian fits on the NumPy subsamples ugtests100 / ugtests150 (hrpa_data.DRAWS).
clear all
do hrpa_setup.do
parity_open ch13

import delimited using "$csv/ugtests100.csv", clear asdouble case(preserve)
regress Final Yr1 Yr2 Yr3
pex ex13_0_ols

local ig prior({sigma2}, igamma(0.01, 0.01))
bayes, gibbs rseed(123) prior({Final:}, normal(0, 10000)) `ig': regress Final Yr1 Yr2 Yr3
pmcmc ex13_1
bayes, rseed(123) prior({Final:Yr1}, normal(0, 0.0025)) prior({Final:Yr2 Yr3 _cons}, normal(0, 10000)) `ig' mcmcsize(20000): regress Final Yr1 Yr2 Yr3
pmcmc ex13_2
bayes, gibbs rseed(123) prior({Final:}, normal(0, 10000)) `ig': regress Final Yr2
pmcmc ex13_3

* conjugate normal model: exact posterior mean and sd of beta (added)
mata:
    y = st_data(., "Final"); X = st_data(., ("Yr1", "Yr2", "Yr3")), J(rows(y), 1, 1)
    Vn = invsym(X'X + I(4)/10000); mun = Vn*X'y
    an = 0.02 + rows(y); dn = 0.02 + y'y - mun'*invsym(Vn)*mun
    st_matrix("cb", mun'); st_matrix("cs", sqrt(diagonal(Vn)*dn/(an - 2))')
end
pnse ex13_6 Yr1 cb[1,1] cs[1,1] Yr2 cb[1,2] cs[1,2] Yr3 cb[1,3] cs[1,3] _cons cb[1,4] cs[1,4]

foreach v in Yr1 Yr2 Yr3 Final {
    egen double z`v' = std(`v')
    replace `v' = z`v'
}
bayes, rseed(123) prior({Final:Yr1}, normal(0, 0.0025)) prior({Final:Yr2 Yr3 _cons}, normal(0, 10000)) `ig' mcmcsize(20000): regress Final Yr1 Yr2 Yr3
pmcmc ex13_4

import delimited using "$csv/ugtests150.csv", clear asdouble case(preserve)
bayes, rseed(123) prior({Final:Yr1}, normal(0.004, `=0.049^2')) prior({Final:Yr2}, normal(0.580, `=0.106^2')) ///
    prior({Final:Yr3}, normal(0.792, `=0.088^2')) prior({Final:_cons}, normal(0, 10000)) `ig' mcmcsize(20000): regress Final Yr1 Yr2 Yr3
pmcmc ex13_5

parity_close
