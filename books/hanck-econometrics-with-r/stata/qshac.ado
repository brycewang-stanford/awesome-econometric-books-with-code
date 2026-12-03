*! qshac.ado -- after regress on tsset data (a contiguous sample in time
* order): replace e(V) by R's sandwich::vcovHAC(), the quadratic-spectral
* kernel with the bandwidth of Andrews (1991) from AR(1) fits to the slope
* scores (intercept weight 0), no prewhitening, and the factor n/(n-k).
* The bandwidth is left in e(bw).
program define qshac, eclass
    tempvar u touse
    tempname V bw
    quietly gen byte `touse' = e(sample)
    quietly predict double `u' if `touse', residuals
    local xs : colnames e(b)
    local cons _cons
    local xs : list xs - cons
    mata: _qshac("`xs'", "`u'", "`touse'", "`V'", "`bw'")
    local names : colfullnames e(b)
    matrix colnames `V' = `names'
    matrix rownames `V' = `names'
    ereturn repost V = `V'
    ereturn scalar bw = scalar(`bw')
end

version 18
mata:
void _qshac(string scalar xs, string scalar uv, string scalar tv, string scalar vname, string scalar bwname)
{
    real matrix X, S, M, G
    real colvector u, y, b, e, w
    real scalar n, k, i, j, rho, s2, num, den, bw, x, last

    X = st_data(., tokens(xs), tv)
    n = rows(X)
    X = X, J(n, 1, 1)
    k = cols(X)
    u = st_data(., uv, tv)
    S = X :* u
    num = 0
    den = 0
    for (i = 1; i <= k - 1; i++) {
        y = S[|2, i \ n, i|]
        G = J(n - 1, 1, 1), S[|1, i \ n - 1, i|]
        b = invsym(G' * G) * G' * y
        e = y - G * b
        rho = b[2]
        s2 = e' * e / (n - 1)
        num = num + 4 * rho^2 * s2^2 / (1 - rho)^8
        den = den + s2^2 / (1 - rho)^4
    }
    bw = 1.3221 * (num / den * n)^(1/5)
    w = J(n, 1, 1)
    for (j = 1; j <= n - 1; j++) {
        x = 6 * pi() * (j / bw) / 5
        w[j + 1] = 25 / (12 * pi()^2 * (j / bw)^2) * (sin(x) / x - cos(x))
    }
    last = 1
    for (j = 1; j <= n; j++) if (abs(w[j]) > 1e-7) last = j
    M = S' * S / n
    for (j = 1; j <= last - 1; j++) {
        G = S[|j + 1, 1 \ n, k|]' * S[|1, 1 \ n - j, k|] / n
        M = M + w[j + 1] * (G + G')
    }
    b = invsym(X' * X)
    st_matrix(vname, n * b * M * b * n / (n - k))
    st_numscalar(bwname, bw)
}
end
