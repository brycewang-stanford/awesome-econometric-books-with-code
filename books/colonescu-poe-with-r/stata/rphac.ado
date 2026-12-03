*! rphac.ado -- R sandwich's HAC covariances after regress, exported for parity
* rphac <id>, kernel(qs|bartlett) bw(andrews|nw) [prewhite adjust]
*   vcovHAC(m):    kernel(qs) bw(andrews) adjust
*   NeweyWest(m):  kernel(bartlett) bw(nw) prewhite     (lag = floor(bandwidth))
*   kernHAC(m):    kernel(qs) bw(andrews) prewhite adjust
* The intercept's estimating function gets weight 0 in the bandwidth rules
* (sandwich's default). Rows must be in time order. Writes b and the HAC se.
program define rphac
    syntax name(name=id), kernel(string) bw(string) [prewhite adjust]
    tempvar e touse
    quietly gen byte `touse' = e(sample)
    quietly predict double `e' if `touse', resid
    local xv : colnames e(b)
    local xv : subinstr local xv "_cons" "", word
    mata: _rphac("`xv'", "`e'", "`touse'", "`kernel'", "`bw'", "`prewhite'" != "", "`adjust'" != "")
    tempname b
    matrix `b' = e(b)
    local names : colnames `b'
    local k = colsof(`b')
    forvalues j = 1/`k' {
        local nm : word `j' of `names'
        file write pfile "`id',`nm'," %21.0g (`b'[1, `j']) "," %21.0g (sqrt(__rphacV[`j', `j'])) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end

mata:
real rowvector _rphac_ar1(real colvector x)
{
    real colvector y, z, b, r
    real matrix Z
    x = x :- mean(x)
    y = x[|2 \ rows(x)|]
    z = x[|1 \ rows(x) - 1|]
    Z = J(rows(z), 1, 1), z
    b = invsym(Z'Z) * Z'y
    r = y - Z * b
    return((b[2], r'r / rows(y)))
}

real matrix _rphac_var1(real matrix U, real matrix Phi)
{
    real matrix Y, Z, A
    Y = U[|2, 1 \ rows(U), cols(U)|]
    Z = U[|1, 1 \ rows(U) - 1, cols(U)|]
    A = invsym(Z'Z) * Z'Y
    Phi = A'
    return(Y - Z * A)
}

void _rphac(string scalar xv, string scalar ev, string scalar tv, string scalar kern,
            string scalar bwrule, real scalar pw, real scalar adj)
{
    real matrix X, U, R, Phi, D, utu, XtXi
    real colvector e, w, hw, sig, wts
    real scalar n0, k, n, j, S, num, den, mm, s0, s1, lag, x, a, L
    real rowvector rs
    X = st_data(., tokens(xv), tv), J(sum(st_data(., tv)), 1, 1)
    e = st_data(., ev, tv)
    U = X :* e
    n0 = rows(U)
    k = cols(U)
    w = J(k, 1, 1)
    w[k] = 0
    D = I(k)
    if (bwrule == "nw") mm = floor((pw ? 3 : 4) * (n0 / 100)^(2/9))
    if (pw) {
        U = _rphac_var1(U, Phi)
        D = luinv(I(k) - Phi)
    }
    n = rows(U)
    if (bwrule == "andrews") {
        num = 0
        den = 0
        for (j = 1; j <= k; j++) {
            if (w[j] == 0) continue
            rs = _rphac_ar1(U[., j])
            den = den + (sqrt(rs[2]) / (1 - rs[1]))^4
            num = num + 4 * rs[1]^2 * rs[2]^2 / (1 - rs[1])^8
        }
        S = 1.3221 * (n * num / den)^(1/5)
    }
    else {
        hw = U * w
        sig = J(mm + 1, 1, .)
        for (j = 0; j <= mm; j++) sig[j + 1] = sum(hw[|1 \ n - j|] :* hw[|j + 1 \ n|]) / n
        s0 = sig[1] + 2 * sum(sig[|2 \ mm + 1|])
        s1 = 2 * sum((1::mm) :* sig[|2 \ mm + 1|])
        S = 1.1447 * ((s1 / s0)^2)^(1/3) * (n + pw)^(1/3)
    }
    if (kern == "bartlett") {
        lag = floor(S)
        wts = 1 :- (0::lag + 1) / (lag + 1)
    }
    else {
        wts = J(n, 1, 1)
        for (j = 1; j < n; j++) {
            x = j / S
            a = 6 * pi() * x / 5
            wts[j + 1] = 25 / (12 * pi()^2 * x^2) * (sin(a) / a - cos(a))
        }
        L = max(select(1::n, abs(wts) :> 1e-7))
        wts = wts[|1 \ L|]
    }
    utu = wts[1] * U'U
    for (j = 2; j <= rows(wts); j++) {
        if (j > n) break
        R = U[|1, 1 \ n - j + 1, k|]' * U[|j, 1 \ n, k|]
        utu = utu + wts[j] * (R + R')
    }
    if (adj) utu = n0 / (n0 - k) * utu
    utu = D * utu * D'
    XtXi = invsym(X'X)
    st_matrix("__rphacV", XtXi * utu * XtXi)
}
end
