* ISLP, lab of Chapter 5 (resampling methods) -- Stata reference run (ch05.do).
* The splits, folds and bootstrap draws are the ones the chapter script drew
* and saved to $isl/draws.
clear all
do isl_setup.do
parity_open ch05

* add the saved columns of draws/<name>.csv to the data in memory, row by row
capture program drop adddraws
program define adddraws
    args name
    generate long row__ = _n
    preserve
    import delimited using "$isl/draws/`name'.csv", clear
    generate long row__ = _n
    tempfile d
    save `d'
    restore
    merge 1:1 row__ using `d', nogenerate
    drop row__
end

* mean squared error on the rows with `test' of the degree-`d' fit on the rows with `train'
capture program drop evalmse
program define evalmse, rclass
    args d train test
    quietly regress mpg hp1-hp`d' if `train'
    tempvar e
    quietly predict double `e' if `test', residuals
    quietly replace `e' = `e'^2
    quietly summarize `e' if `test'
    return scalar mse = r(mean)
end

use "$isl/Auto.dta", clear
mata: isl_store(isl_poly(st_data(., "horsepower"), 5), "hp")
adddraws auto_validation
foreach rs in 0 3 {
    local args
    forvalues d = 1/3 {
        evalmse `d' train_rs`rs' !train_rs`rs'
        local args `args' degree`d' `r(mse)'
    }
    pnum sec5_3_1_valid_rs`rs' `args'
}

* leave-one-out: 392 refits per degree
generate double e2 = .
local args
forvalues d = 1/5 {
    forvalues i = 1/`=_N' {
        quietly regress mpg hp1-hp`d' if _n != `i'
        quietly predict double yh_ in `i', xb
        quietly replace e2 = (mpg - yh_)^2 in `i'
        drop yh_
    }
    quietly summarize e2
    local args `args' degree`d' `r(mean)'
}
pnum sec5_3_2_loocv `args'

* ten-fold CV with the lab's folds
adddraws auto_kfold
local args
forvalues d = 1/5 {
    local s 0
    forvalues k = 1/10 {
        evalmse `d' fold!=`k' fold==`k'
        local s = `s' + r(mse)
    }
    local args `args' degree`d' `=`s'/10'
}
pnum sec5_3_2_kfold `args'

* ten random half splits (ShuffleSplit)
adddraws auto_shuffle
matrix M = J(10, 1, .)
forvalues k = 1/10 {
    evalmse 1 !test`k' test`k'
    matrix M[`k', 1] = r(mse)
}
mata: m = st_matrix("M"); st_numscalar("mm", mean(m)); st_numscalar("sdm", sqrt(mean((m :- mean(m)):^2)))
pnum sec5_3_2_shuffle first M[1,1] mean mm sd sdm

* bootstrap: each saved column is the frequency weight of one draw
use "$isl/Portfolio.dta", clear
quietly correlate X Y, covariance
local alpha = (r(Var_2) - r(cov_12)) / (r(Var_1) + r(Var_2) - 2*r(cov_12))
adddraws portfolio_boot
matrix A = J(1000, 1, .)
forvalues b = 1/1000 {
    quietly correlate X Y [fweight=w`b'] if w`b' > 0, covariance
    matrix A[`b', 1] = (r(Var_2) - r(cov_12)) / (r(Var_1) + r(Var_2) - 2*r(cov_12))
}
mata: a = st_matrix("A"); st_numscalar("bse", sqrt(mean((a :- mean(a)):^2)))
pnum sec5_3_3_alpha alpha_hat `alpha' boot_se bse

use "$isl/Auto.dta", clear
generate double hp2 = horsepower^2
adddraws auto_boot10
matrix L = J(1000, 2, .)
forvalues b = 1/1000 {
    quietly regress mpg horsepower [fweight=w`b'] if w`b' > 0
    matrix L[`b', 1] = _b[_cons]
    matrix L[`b', 2] = _b[horsepower]
}
drop w*
adddraws auto_boot0
matrix Q = J(1000, 3, .)
forvalues b = 1/1000 {
    quietly regress mpg horsepower hp2 [fweight=w`b'] if w`b' > 0
    matrix Q[`b', 1] = _b[_cons]
    matrix Q[`b', 2] = _b[horsepower]
    matrix Q[`b', 3] = _b[hp2]
}
mata:
L = st_matrix("L"); Q = st_matrix("Q")
sl = sqrt(mean((L :- mean(L)):^2)); sq = sqrt(mean((Q :- mean(Q)):^2))
st_numscalar("l1", sl[1]); st_numscalar("l2", sl[2])
st_numscalar("q1", sq[1]); st_numscalar("q2", sq[2]); st_numscalar("q3", sq[3])
end
pnum sec5_3_3_boot_lin intercept l1 horsepower l2
pnum sec5_3_3_boot_quad intercept q1 horsepower q2 hp2 q3
regress mpg horsepower
pex sec5_3_3_ols_lin
regress mpg horsepower hp2
pex sec5_3_3_ols_quad

parity_close
