*! pmq.ado -- MTS's multivariate Ljung-Box Q_k(m) and MarchTest (book-local)
* pmq <id> <lags> <adj> <varlist>: mq(x, lags, adj), terms Q<m> for m = 1..lags
*     and p<m> where the degrees of freedom k^2 m - adj exceed k^2 - 1.
* pmq <id> <lags> 0 <varlist>, march: the rank-based, Q_k(m) and robust
*     statistics of MarchTest(x) (terms rank, rank_p, Qk, Qk_p, robust,
*     robust_p); the Q(m) statistic is pmarch.ado.
* Stata has no multivariate portmanteau test; this is MTS's formula in Mata:
* Q_k(m) = T^2 sum_l tr(G_l' G_0^-1 G_l G_0^-1)/(T - l), G_0 the sample
* covariance, G_l = A'B/(T - 1) with the blocks x[l+1..T] and x[1..T-l] each
* centred on its own mean.
program define pmq
    gettoken id 0 : 0
    gettoken m 0 : 0
    gettoken adj 0 : 0
    syntax varlist [, march]
    marksample touse
    tempname R
    mata: _pmq("`varlist'", "`touse'", `m', `adj', "`march'" != "", "`R'")
    if "`march'" != "" {
        pnum `id' rank `R'[1,1] rank_p `R'[1,2] Qk `R'[2,1] Qk_p `R'[2,2] robust `R'[3,1] robust_p `R'[3,2]
    }
    else {
        local k : word count `varlist'
        forvalues j = 1/`m' {
            pnum `id' Q`j' `R'[`j',1]
            if `k'*`k'*`j' - `adj' > `k'*`k' - 1 {
                pnum `id' p`j' `R'[`j',2]
            }
        }
    }
end

mata:
real rowvector _pmq_terms(real matrix X, real scalar h)
{
    real scalar T, l
    real matrix G0i, A, B, G
    real rowvector out
    T = rows(X)
    G0i = invsym(variance(X))
    out = J(1, h, .)
    for (l = 1; l <= h; l++) {
        A = X[|l + 1, 1 \ T, .|]
        A = A :- mean(A)
        B = X[|1, 1 \ T - l, .|]
        B = B :- mean(B)
        G = A' * B / (T - 1)
        out[l] = T * T * trace(G' * G0i * G * G0i) / (T - l)
    }
    return(out)
}

real colvector _pmq_acf(real colvector z, real scalar h)
{
    real scalar T, j, c0
    real colvector d, r
    T = rows(z)
    d = z :- mean(z)
    c0 = d' * d
    r = J(h, 1, .)
    for (j = 1; j <= h; j++) r[j] = (d[|j + 1 \ T|]' * d[|1 \ T - j|]) / c0
    return(r)
}

real colvector _pmq_rank(real colvector e)
{
    real scalar n, i, j
    real colvector o, s, rk
    n = rows(e)
    o = order(e, 1)
    s = e[o]
    rk = J(n, 1, .)
    i = 1
    while (i <= n) {
        j = i
        while (j < n) {
            if (s[j + 1] != s[i]) break
            j++
        }
        rk[o[|i \ j|]] = J(j - i + 1, 1, (i + j) / 2)
        i = j + 1
    }
    return(rk)
}

void _pmq(string scalar vars, string scalar touse, real scalar h, real scalar adj,
          real scalar march, string scalar out)
{
    real matrix X, R, A, S
    real scalar T, k, m, df, q2, cut, hq
    real colvector e, rr, l, mu, v1, s
    real rowvector Q
    X = st_data(., tokens(vars), touse)
    T = rows(X)
    k = cols(X)
    if (!march) {
        Q = runningsum(_pmq_terms(X, h))
        R = J(h, 2, .)
        for (m = 1; m <= h; m++) {
            df = k * k * m - adj
            R[m, 1] = Q[m]
            R[m, 2] = (df > k * k - 1 ? chi2tail(df, Q[m]) : 1)
        }
        st_matrix(out, R)
        return
    }
    A = X :- mean(X)
    e = rowsum((A * invsym(variance(X))) :* A) :- k
    rr = _pmq_acf(_pmq_rank(e), h)
    l = (1::h)
    mu = -(T :- l) :/ (T * (T - 1))
    v1 = (5 * T^4 :- (5 :* l :+ 9) :* T^3 :+ 9 :* (l :- 2) :* T^2 :+ 2 :* l :* (5 :* l :+ 8) :* T :+ 16 :* l:^2) :/ (5 * (T - 1)^2 * T^2 * (T + 1))
    q2 = sum((rr - mu):^2 :/ v1)
    S = X:^2
    R = J(3, 2, .)
    R[1, 1] = q2
    R[1, 2] = chi2tail(h, q2)
    R[2, 1] = sum(_pmq_terms(S, h))
    R[2, 2] = chi2tail(k * k * h, R[2, 1])
    s = sort(e, 1)
    hq = (T - 1) * 0.95 + 1
    cut = s[floor(hq)] + (hq - floor(hq)) * (s[floor(hq) + 1] - s[floor(hq)])
    R[3, 1] = sum(_pmq_terms(select(S, e :<= cut), h))
    R[3, 2] = chi2tail(k * k * h, R[3, 1])
    st_matrix(out, R)
}
end
