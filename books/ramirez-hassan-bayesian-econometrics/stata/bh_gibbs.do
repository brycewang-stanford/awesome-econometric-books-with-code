* bh_gibbs.do -- Mata Gibbs samplers used where Stata's bayes:/bayesmh adaptive
* Metropolis-Hastings does not mix (efficiency ~0.001). Results: posterior means
* in matrix GB, Monte Carlo s.e. by batch means (50 batches) in matrix GSE.
mata:
mata clear
// Seemingly unrelated regressions (also the two-equation IV model):
// beta ~ N(0, c0 I), Sigma ~ IW(nu, V I); beta | Sigma normal, Sigma | beta IW.
void surgibbs(string rowvector yv, string rowvector xl, real scalar c0, real scalar nu, real scalar Vs,
              real scalar S, real scalar B)
{
    real matrix y, XtX, XtY, E, Sigma, Si, P, V, D, bm, Z, Sc, Xi
    real colvector b, v
    real rowvector k, lo, hi
    real scalar N, M, K, i, j, s, g
    pointer(real matrix) rowvector Xp
    y = st_data(., yv); N = rows(y); M = cols(y)
    Xp = J(1, M, NULL); k = J(1, M, .)
    for (i = 1; i <= M; i++) {
        Xi = st_data(., tokens(xl[i])); Xp[i] = &(Xi[., .]); k[i] = cols(Xi)
    }
    K = sum(k); lo = J(1, M, 1)
    for (i = 2; i <= M; i++) lo[i] = lo[i - 1] + k[i - 1]
    hi = lo + k :- 1
    XtX = J(K, K, 0); XtY = J(K, M, 0)
    for (i = 1; i <= M; i++) {
        for (j = 1; j <= M; j++) XtX[|lo[i], lo[j] \ hi[i], hi[j]|] = (*Xp[i])' * (*Xp[j])
        XtY[|lo[i], 1 \ hi[i], M|] = (*Xp[i])' * y
    }
    E = J(N, M, .)
    for (i = 1; i <= M; i++) E[., i] = y[., i] - (*Xp[i]) * (invsym((*Xp[i])' * (*Xp[i])) * (*Xp[i])' * y[., i])
    Sigma = E'E / N
    D = J(S, K, .)
    for (s = 1; s <= S + B; s++) {
        Si = invsym(Sigma); P = I(K) / c0; v = J(K, 1, 0)
        for (i = 1; i <= M; i++) {
            for (j = 1; j <= M; j++) P[|lo[i], lo[j] \ hi[i], hi[j]|] = P[|lo[i], lo[j] \ hi[i], hi[j]|] + Si[i, j] * XtX[|lo[i], lo[j] \ hi[i], hi[j]|]
            v[|lo[i] \ hi[i]|] = v[|lo[i] \ hi[i]|] + XtY[|lo[i], 1 \ hi[i], M|] * Si[i, .]'
        }
        V = invsym(P); V = (V + V') / 2
        b = V * v + cholesky(V) * rnormal(K, 1, 0, 1)
        for (i = 1; i <= M; i++) E[., i] = y[., i] - (*Xp[i]) * b[|lo[i] \ hi[i]|]
        Sc = invsym(Vs * I(M) + E'E); Sc = (Sc + Sc') / 2
        Z = rnormal(nu + N, M, 0, 1) * cholesky(Sc)'
        Sigma = invsym(Z'Z)
        if (s > B) D[s - B, .] = b'
    }
    gstore(D)
}
// Binary probit by Albert and Chib (1993) data augmentation, beta ~ N(0, c0 I).
void probitgibbs(string scalar yv, string scalar xv, real scalar c0, real scalar S, real scalar B)
{
    real matrix X, V, L, D
    real colvector y, b, mu, u, p0, z
    real scalar s, K
    y = st_data(., yv); X = st_data(., tokens(xv)); K = cols(X)
    V = invsym(I(K) / c0 + X'X); V = (V + V') / 2; L = cholesky(V)
    b = J(K, 1, 0); D = J(S, K, .)
    for (s = 1; s <= S + B; s++) {
        mu = X * b
        p0 = normal(-mu)
        u = runiform(rows(y), 1)
        // y = 1: z > 0, i.e. u in (Phi(-mu), 1); y = 0: z < 0, u in (0, Phi(-mu))
        z = mu + invnormal(y :* (p0 + u :* (1 :- p0)) + (1 :- y) :* (u :* p0))
        b = V * (X' * z) + L * rnormal(K, 1, 0, 1)
        if (s > B) D[s - B, .] = b'
    }
    gstore(D)
}
// Normal random-intercept model, (beta, u) drawn jointly (blocked Gibbs):
// beta ~ N(0, c0 I), u_g ~ N(0, tau2), tau2 ~ IG(ta, tb), sigma2 ~ IG(sa, sb).
// Draws stored as (beta', tau2, sigma2).
void mixgibbs(string scalar yv, string scalar xv, string scalar gv, real scalar c0, real scalar ta,
              real scalar tb, real scalar sa, real scalar sb, real scalar S, real scalar B)
{
    real matrix X, Z, W, WtW, P, V, D
    real colvector y, g, Wty, th, e, u, pd
    real scalar N, K, G, s, t2, s2
    y = st_data(., yv); X = st_data(., tokens(xv)); g = st_data(., gv)
    N = rows(y); K = cols(X)
    Z = designmatrix(g); G = cols(Z)
    W = (X, Z); WtW = W'W; Wty = W'y
    t2 = 1; s2 = variance(y) / 2
    D = J(S, K + 2, .)
    for (s = 1; s <= S + B; s++) {
        pd = (J(K, 1, 1 / c0) \ J(G, 1, 1 / t2))
        P = WtW / s2 + diag(pd)
        V = invsym(P); V = (V + V') / 2
        th = V * (Wty / s2) + cholesky(V) * rnormal(K + G, 1, 0, 1)
        u = th[|K + 1 \ K + G|]
        e = y - W * th
        s2 = 1 / rgamma(1, 1, sa + N / 2, 1 / (sb + e'e / 2))
        t2 = 1 / rgamma(1, 1, ta + G / 2, 1 / (tb + u'u / 2))
        if (s > B) D[s - B, .] = (th[|1 \ K|]', t2, s2)
    }
    gstore(D)
}
// Independence Metropolis-Hastings: proposals from a multivariate t (5 df) centred at
// the maximum-likelihood estimate m with scale matrix V; lp() is the log posterior.
real matrix indmh(pointer(real scalar function) scalar lp, real colvector m, real matrix V,
                  real scalar S, real scalar B)
{
    real matrix L, D
    real colvector z, th, prop
    real scalar s, K, w, wn, acc
    K = rows(m); L = cholesky((V + V')/2); D = J(S, K, .)
    th = m; w = (*lp)(th); acc = 0          // log weight: posterior / proposal density
    for (s = 1; s <= S + B; s++) {
        z = rnormal(K, 1, 0, 1) / sqrt(rchi2(1, 1, 5)/5)
        prop = m + L*z
        wn = (*lp)(prop) + (5 + K)/2*ln(1 + z'z/5)
        if (wn < . & ln(runiform(1, 1)) < wn - w) {
            th = prop; w = wn; acc++
        }
        if (s > B) D[s - B, .] = th'
    }
    printf("acceptance rate %5.3f\n", acc/(S + B))
    return(D)
}
// Ordered probit (link 1) or logit (link 2): theta = (beta, cut1, log distances between
// the cut points); beta and cut1 ~ N(0, c0), log distances ~ N(0, cg).
real scalar ordlp(real colvector th)
{
    external real matrix OX
    external real colvector Oy
    external real scalar Oc0, Ocg, Olink
    real colvector c, xb, u, l, p
    real scalar K, J, j
    K = cols(OX); J = rows(th) - K + 1
    c = J(J - 1, 1, .); c[1] = th[K + 1]
    for (j = 2; j <= J - 1; j++) c[j] = c[j - 1] + exp(th[K + j])
    c = -1e6 \ c \ 1e6
    xb = OX*th[|1 \ K|]
    u = c[Oy :+ 1] - xb; l = c[Oy] - xb
    p = (Olink == 1 ? normal(u) - normal(l) : invlogit(u) - invlogit(l))
    if (min(p) <= 0) return(.)
    return(sum(ln(p)) - 0.5*sum(th[|1 \ K + 1|]:^2)/Oc0 - 0.5*sum(th[|K + 2 \ rows(th)|]:^2)/Ocg)
}
// After oprobit / ologit: outcomes coded 1..J in yv, regressors xv, estimates in e(b), e(V).
void ordbayes(string scalar yv, string scalar xv, real scalar link, real scalar c0, real scalar cg,
              real scalar S, real scalar B)
{
    external real matrix OX
    external real colvector Oy
    external real scalar Oc0, Ocg, Olink
    real colvector b, m, d
    real matrix A, D
    real scalar K, P, j, s
    Oy = st_data(., yv); OX = st_data(., tokens(xv)); Oc0 = c0; Ocg = cg; Olink = link
    b = st_matrix("bml")'; P = rows(b); K = cols(OX); m = b; A = I(P)
    for (j = K + 2; j <= P; j++) {
        m[j] = ln(b[j] - b[j - 1]); A[j, j] = 1/(b[j] - b[j - 1]); A[j, j - 1] = -A[j, j]
    }
    D = indmh(&ordlp(), m, A*st_matrix("Vml")*A', S, B)
    for (j = K + 2; j <= P; j++) D[., j] = D[., j - 1] + exp(D[., j])    // back to the cut points
    gstore(D)
}
void gstore(real matrix D)
{
    real matrix bm
    real scalar g, nb, S, K
    S = rows(D); K = cols(D); nb = floor(S / 50)
    bm = J(50, K, .)
    for (g = 1; g <= 50; g++) bm[g, .] = mean(D[|(g - 1) * nb + 1, 1 \ g * nb, K|])
    st_matrix("GB", mean(D))
    st_matrix("GSE", sqrt(diagonal(variance(bm)) / 50)')
}
end

* gwrite <id> <names>: write GB / GSE with the given term names
capture program drop gwrite
program define gwrite
    gettoken id names : 0
    local K : word count `names'
    forvalues j = 1/`K' {
        local nm : word `j' of `names'
        file write pfile "`id',`nm'," %21.0g (GB[1,`j']) "," %21.0g (GSE[1,`j']) _n
    }
    file write pfile "`id',_N,`=_N'," _n
end
