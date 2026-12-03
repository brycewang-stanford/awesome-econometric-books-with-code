* Hanck, Arnold, Gerber and Schmelzer, Introduction to Econometrics with R,
* Chapter 4 -- linear regression with one regressor (ch04.do). The simulated
* data are the ones ch04_linear_regression_one_regressor.py writes to
* $hk/sim (run it first).
clear all
do hk_setup.do
parity_open ch04

import delimited "$hk/CASchools.csv", asdouble clear
gen double STR = students/teachers
gen double score = (read + math)/2

* 4.2 summary: mean, sd and type-7 quantiles
local args
foreach v in STR score {
    quietly summarize `v'
    scalar m_`v' = r(mean)
    scalar s_`v' = r(sd)
    local args `args' Average_`v' m_`v' SD_`v' s_`v'
    foreach p in 10 25 40 50 60 75 90 {
        pq7 `v' `p'/100
        scalar q`p'_`v' = r(q)
        local args `args' q`p'_`v' q`p'_`v'
    }
}
pnum sec4_2_summary `args'

quietly correlate STR score
scalar r = r(rho)
quietly summarize STR
scalar mx = r(mean)
quietly summarize score
scalar my = r(mean)
gen double cxy = (STR - mx)*(score - my)
gen double cxx = (STR - mx)^2
quietly summarize cxy
scalar sxy = r(sum)
quietly summarize cxx
scalar b1 = sxy/r(sum)
pnum sec4_2_formula cor r beta_1 b1 beta_0 my-b1*mx

regress score STR
pex sec4_2_lm
pnum sec4_3_fit R2 1-e(rss)/(e(rss)+e(mss)) R2_sp e(r2) SER e(rmse)

* 4.4 the least squares assumptions
import delimited "$hk/sim/ch04_assumption1.csv", asdouble case(preserve) clear
regress Y X
pex sec4_4_simple
gen double X2 = X^2
regress Y X X2
pex sec4_4_quadratic

import delimited "$hk/sim/ch04_outlier.csv", asdouble case(preserve) clear
regress Y X
pex sec4_4_outlier
regress Y X if _n != 9
pex sec4_4_no_outlier

* 4.5 simulation study 1: the population, the sample indices, OLS in Mata
import delimited "$hk/sim/ch04_population.csv", asdouble case(preserve) clear
mata:
P = st_data(., ("X", "u", "Y"))
X = P[., 1]; u = P[., 2]; Y = P[., 3]; n = 100
H = 1 :- mean(X)/mean(X:^2) :* X
st_numscalar("var_b0", variance(H :* u)/(n*mean(H:^2)^2))
st_numscalar("var_b1", variance((X :- mean(X)) :* u)/(n*variance(X)^2))
end
import delimited "$hk/sim/ch04_indices.csv", clear
mata:
I = st_data(., .)
R = rows(I)
b = J(R, 2, .)
for (r = 1; r <= R; r++) {
    x = X[I[r, .]']; y = Y[I[r, .]']
    xc = x :- mean(x)
    b1 = sum(xc :* (y :- mean(y)))/sum(xc:^2)
    b[r, .] = (mean(y) - b1*mean(x), b1)
}
st_numscalar("mv0", variance(b[., 1]))
st_numscalar("mv1", variance(b[., 2]))
st_numscalar("mm0", mean(b[., 1]))
st_numscalar("mm1", mean(b[., 2]))
end
pnum sec4_5_sim1 var_b0 var_b0 var_b1 var_b1 mc_var_b0 mv0 mc_var_b1 mv1 mc_mean_b0 mm0 mc_mean_b1 mm1

* 4.5 simulation study 3
import delimited "$hk/sim/ch04_bvn.csv", asdouble case(preserve) clear
quietly summarize X
gen byte far = abs(r(mean) - X) > 1
regress Y X if far
pex sec4_5_set1
regress Y X if !far
pex sec4_5_set2

parity_close
