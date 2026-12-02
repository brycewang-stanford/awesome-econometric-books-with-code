* Doğan and Taşpınar, Chapter 14 -- linear regression with one regressor (ch14.do).
* The Monte Carlo of the last section reads the population and the sample
* indices that ch14_linear_regression_one_regressor.py writes to $dg/sim.
clear all
do dg_setup.do
parity_open ch14

import delimited "$dg/caschool.csv", clear asdouble
psum sec14_1_summ str testscr
regress testscr str
pex sec14_2_ols
predict e, resid
predict yhat, xb
pnum sec14_2_resid e1 e[1] e2 e[2] e3 e[3] e4 e[4] e5 e[5]
pnum sec14_2_fitted yhat1 yhat[1] yhat2 yhat[2] yhat3 yhat[3] yhat4 yhat[4] yhat5 yhat[5]
pnum sec14_3_fit r2 e(r2) ser e(rmse)

* Asymptotic distribution: 1,000 samples of n = 50, 100, 200, 500
import delimited "$dg/sim/ch14_population.csv", clear asdouble case(preserve)
tempfile pop
save `pop'
program define ols1, rclass
    syntax [in]
    quietly regress Y X `in'
    return scalar b0 = _b[_cons]
    return scalar b1 = _b[X]
end
foreach n in 50 100 200 500 {
    import delimited "$dg/sim/ch14_draws.csv", clear
    keep if n == `n'
    gen long order = _n
    merge m:1 idx using `pop', keep(match) nogenerate
    sort order
    mcrun14 ols1, reps(1000) n(`n') stats(b0 b1)
    quietly summarize b0
    local m0 = r(mean)
    local s0 = r(sd)
    quietly summarize b1
    pnum sec14_5_sim_n`n' mean_b0 `m0' sd_b0 `s0' mean_b1 r(mean) sd_b1 r(sd)
}

parity_close
