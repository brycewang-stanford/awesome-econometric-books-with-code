* Gaillac and L'Hour, Chapter 2 -- ridge regression (Lemma 2.1).
* The draw is written by ch02_statistical_tools.py. Ridge with a fixed penalty
* on centred, unscaled covariates (scikit-learn's Ridge): normal equations in Mata.
clear
do gl_setup.do
parity_open ch02

import delimited using "$gl/sim/ch02_ridge.csv", clear asdouble
mata:
    X = st_data(., "x1-x500"); y = st_data(., "y")
    xm = mean(X); ym = mean(y)
    XX = cross(X :- xm, X :- xm); Xy = cross(X :- xm, y :- ym)
    for (i = -4; i <= 5; i++) {
        b = cholsolve(XX + 10^i*I(500), Xy)
        st_matrix("R" + strofreal(i + 4), (b[1..10]', ym - xm*b))
    }
    s = svdsv(X)
    st_matrix("SV", (s[1..5]', s[496..500]'))
end
forvalues i = -4/5 {
    local tag = cond(`i' < 0, "m" + string(-`i'), string(`i'))
    matrix R = R`=`i' + 4'
    pmat ex2_1_ridge_`tag' R
}

regress y x1-x500
forvalues j = 1/10 {
    file write pfile "ex2_2_ols,x`j'," %21.0g (_b[x`j']) "," %21.0g (_se[x`j']) _n
}
file write pfile "ex2_2_ols,_N," %21.0g (e(N)) "," _n
pmat ex2_2_sv SV

parity_close
