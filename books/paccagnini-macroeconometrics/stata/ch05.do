* Paccagnini, Macroeconometrics, Chapter 5 -- example_bvar_minnesota.py.
* The posterior means are computed in Mata: the book's dummy-observation
* prior (OLS on the stacked data) and the closed form of the Litterman
* prior with a fixed covariance (bayes, minnfixedcovprior: var samples it).
clear all
do pa_setup.do
parity_open ch05

import delimited using "$pa/fred3.csv", clear asdouble
tsset q, quarterly
generate double gdp_growth = 400*(ln(gdpc1) - ln(L.gdpc1))
generate double inflation = 400*(ln(gdpdef) - ln(L.gdpdef))
keep if inrange(q, tq(1970q1), tq(2007q4)) & !missing(gdp_growth, inflation, fedfunds)
tsset q, quarterly
local V gdp_growth inflation fedfunds

* the book's scale: AR(1) standard error on the whole sample
local i = 0
foreach x of local V {
    local ++i
    quietly regress `x' L.`x'
    scalar sig`i' = e(rmse)
    pnum ex5_1_ar_sigma `x' sig`i'
}

* Litterman scales: AR(4) residual variance, divisor n, on the VAR sample
quietly var `V', lags(1/4)
generate byte vs = e(sample)
local i = 0
foreach x of local V {
    local ++i
    quietly regress `x' L(1/4).`x' if vs
    scalar s2_`i' = e(rss)/e(N)
    pnum ex5_3_ar_var `x' s2_`i'
}
local N = e(N)

mata:
    Yall = st_data(., "gdp_growth inflation fedfunds")
    T = rows(Yall); K = 3; p = 4
    Y = Yall[(p+1)..T, .]
    X = J(T-p, 1, 1)
    for (l = 1; l <= p; l++) X = X, Yall[(p+1-l)..(T-l), .]
    // ---- the book's dummy observations
    sig = (st_numscalar("sig1"), st_numscalar("sig2"), st_numscalar("sig3"))
    lam1 = 0.2; lam3 = 1; lam4 = 1e5
    Yd = J(K*p + K + 1, K, 0); Xd = J(K*p + K + 1, 1 + K*p, 0)
    row = 0
    for (l = 1; l <= p; l++) {
        for (i = 1; i <= K; i++) {
            row++
            Yd[row, i] = sig[i] / (lam1 * l^lam3)
            Xd[row, 1 + (l-1)*K + i] = sig[i] / (lam1 * l^lam3)
        }
    }
    for (i = 1; i <= K; i++) {
        row++
        Yd[row, i] = sig[i] / lam1
        for (l = 1; l <= p; l++) Xd[row, 1 + (l-1)*K + i] = sig[i] / lam1
    }
    Xd[row+1, 1] = lam4
    Xs = Xd \ X; Ys = Yd \ Y
    B = qrsolve(Xs, Ys)
    E = Ys - Xs*B
    nu = rows(Ys) - cols(Xs)
    Sig = (E'E) / (nu - K - 1)
    vn = ("gdp_growth", "inflation", "fedfunds")
    for (i = 1; i <= K; i++) {
        for (j = 2; j <= rows(B); j++) {
            l = floor((j-2)/K) + 1; k = mod(j-2, K) + 1
            st_numscalar("x", B[j, i])
            stata(sprintf("pnum ex5_2_dummy_%s L%g_%s x", vn[i], l, vn[k]))
        }
    }
    st_numscalar("x", nu)
    stata("pnum ex5_2_sigma nu x")
    for (i = 1; i <= K; i++) {
        for (j = 1; j <= i; j++) {
            st_numscalar("x", Sig[i, j])
            stata(sprintf("pnum ex5_2_sigma s%g%g x", i, j))
        }
    }
    // ---- Litterman prior, Sigma fixed at diag(s2): regressors L1 (all), ..., L4, _cons
    s2 = (st_numscalar("s2_1"), st_numscalar("s2_2"), st_numscalar("s2_3"))
    lam2 = 0.5; lam4 = 100
    Z = X[., 2..cols(X)], X[., 1]
    m = cols(Z)
    for (i = 1; i <= K; i++) {
        v = J(m, 1, .); mu = J(m, 1, 0)
        for (l = 1; l <= p; l++) {
            for (k = 1; k <= K; k++) {
                j = (l-1)*K + k
                if (k == i) {
                    v[j] = (lam1 / l^lam3)^2
                    if (l == 1) mu[j] = 1
                }
                else v[j] = (s2[i] / s2[k]) * (lam1 * lam2 / l^lam3)^2
            }
        }
        v[m] = s2[i] * (lam1 * lam4)^2
        Vi = diag(1 :/ v)
        Pi = invsym(Z'Z / s2[i] + Vi)
        b = Pi * (Z'Y[., i] / s2[i] + Vi * mu)
        sd = sqrt(diagonal(Pi))
        for (j = 1; j <= m; j++) {
            if (j < m) {
                l = floor((j-1)/K) + 1; k = mod(j-1, K) + 1
                nm = sprintf("L%g_%s", l, vn[k])
            }
            else nm = "_cons"
            st_numscalar("x", b[j]); st_numscalar("y", sd[j])
            stata(sprintf(`"file write pfile "ex5_3_minn_%s,%s," %%21.0g (x) "," %%21.0g (y) _n"', vn[i], nm))
        }
        stata(sprintf(`"file write pfile "ex5_3_minn_%s,_N,%g," _n"', vn[i], rows(Z)))
    }
end
parity_close
