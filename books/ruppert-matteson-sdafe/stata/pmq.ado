*! pmq.ado -- multivariate Ljung-Box statistics (book-local parity helper)
* pmq <id> <lags> <varlist>: Q1 ... Q<lags> of SDAFE2.R's mq (mLjungBox), on the
* observations where every variable is present:
* Q(m) = n^2 sum_{i<=m} tr(G_i' G_0^-1 G_i G_0^-1) / (n - i), where G_0 is the
* sample covariance and G_i = sum_t (x_t - xbar_(i+1..n))(x_(t-i) - xbar_(1..n-i))' / (n - 1).
program define pmq
    gettoken id 0 : 0
    gettoken lags vars : 0
    tempvar ok
    quietly generate byte `ok' = 1
    foreach v of local vars {
        quietly replace `ok' = 0 if missing(`v')
    }
    tempname Q
    mata: _pmq("`vars'", "`ok'", `lags', "`Q'")
    local out
    forvalues m = 1/`lags' {
        local out `out' Q`m' `Q'[1,`m']
    }
    pnum `id' `out'
end

mata:
void _pmq(string scalar vars, string scalar ok, real scalar lags, string scalar qname)
{
    real matrix X, Gi, G, x1, x2
    real rowvector Q
    real scalar n, i, q
    X = st_data(., tokens(vars), ok)
    n = rows(X)
    Gi = invsym(variance(X))
    Q = J(1, lags, .)
    q = 0
    for (i = 1; i <= lags; i++) {
        x1 = X[(i+1)..n, .]
        x2 = X[1..(n-i), .]
        G = (x1 :- mean(x1))' * (x2 :- mean(x2)) / (n - 1)
        q = q + n^2 * trace(G' * Gi * G * Gi) / (n - i)
        Q[i] = q
    }
    st_matrix(qname, Q)
}
end
