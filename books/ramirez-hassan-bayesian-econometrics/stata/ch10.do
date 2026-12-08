* Ramirez-Hassan, Introduction to Bayesian Econometrics, Chapter 10 (ch10.do).
clear all
do bh_setup.do
parity_open ch10

* 10.2 enumeration of the 1024 models, g = N = 1000, uniform model prior
import delimited using "$sim/bma.csv", clear asdouble
bmaregress y x1-x10, gprior(fixed 1000) mprior(uniform)
matrix b = e(b_bma)
matrix V = e(V_bma)
matrix P = e(pip)
local names : colnames b
local k = colsof(b)
forvalues j = 1/`k' {
    local nm : word `j' of `names'
    file write pfile "ex10_2_enum,`nm'," %21.0g (b[1,`j']) "," %21.0g (sqrt(V[`j',`j'])) _n
}
file write pfile "ex10_2_enum,_N," %21.0g (e(N)) "," _n
local pn : colnames P
forvalues j = 1/`k' {
    local nm : word `j' of `pn'
    if "`nm'" != "_cons" file write pfile "ex10_2_pip,pip_`nm'," %21.0g (P[1,`j']) ",0" _n
}

* 10.4 analytic log marginal likelihoods, Bayes factor and Savage-Dickey ratio
import delimited using "$sim/gelfand_dey.csv", clear asdouble
gen double one = 1
mata:
real scalar lml(real matrix X, real colvector y, real scalar c0, real scalar a0, real scalar d0) {
    n = rows(X); k = cols(X)
    Bn = invsym(I(k)/c0 + X'X); bn = Bn*X'y
    dn = d0 + y'y - bn'*invsym(Bn)*bn; an = a0 + n
    return((n/2)*log(1/pi()) + (a0/2)*log(d0) - (an/2)*log(dn) + 0.5*(ln(det(Bn)) - k*ln(c0)) + lngamma(an/2) - lngamma(a0/2))
}
y = st_data(., "y")
X = st_data(., ("one", "x1", "x2", "x3", "x4"))
l2 = lml(X, y, .5, 4, 4)
l1 = lml(X[., 1..4], y, .5, 4, 4)
Bn = invsym(I(5)/.5 + X'X); bn = Bn*X'y
an = 4 + rows(y); dn = 4 + y'y - bn'*invsym(Bn)*bn
s = sqrt(dn*Bn[5,5]/an)
post0 = tden(an, (0 - bn[5])/s)/s
s0 = sqrt(4*.5/4)
prior0 = tden(4, 0)/s0
st_matrix("R", (l2, l1, 2*(l2 - l1), post0/prior0))
end
matrix colnames R = lml_m2 lml_m1 two_log_bf21 sd_ratio_10
pmat ex10_4 R

parity_close
