* hrpa_mcmc.do -- Mata samplers used where the adaptive Metropolis-Hastings chain of
* Stata's bayes: does not mix. Results: posterior means in matrix GB, Monte Carlo
* s.e. by batch means (50 batches) in matrix GSE.
mata:
mata clear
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
// Random-intercept logit with the intercept integrated out by 30-point Gauss-Hermite
// quadrature: theta = (beta, ln var); beta ~ N(0, c0), var ~ IG(a, b).
real scalar rilp(real colvector th)
{
    external real matrix OX, Ogh, Oinfo
    external real colvector Oy
    external real scalar Oc0, Oa, Ob
    real matrix E, L
    real colvector xb, mx
    real scalar K, v
    K = cols(OX); v = exp(th[K + 1]); xb = OX*th[|1 \ K|]
    E = J(1, cols(Ogh), xb) :+ sqrt(2*v)*Ogh[1, .]
    L = panelsum((2*Oy :- 1) :* E - ln(1 :+ exp((2*Oy :- 1) :* E)), Oinfo) :+ ln(Ogh[2, .])
    mx = rowmax(L)
    // the prior density of ln var is that of var times var
    return(sum(mx + ln(rowsum(exp(L :- mx)))) - 0.5*sum(th[|1 \ K|]:^2)/Oc0 - Oa*ln(v) - Ob/v)
}
void ribayes(string scalar yv, string scalar xv, string scalar gv, real scalar c0, real scalar a, real scalar b,
             real scalar S, real scalar B)
{
    external real matrix OX, Ogh, Oinfo
    external real colvector Oy
    external real scalar Oc0, Oa, Ob
    real colvector m
    real matrix A, D
    real scalar P
    Oy = st_data(., yv); OX = st_data(., tokens(xv)); Oinfo = panelsetup(st_data(., gv), 1)
    Oc0 = c0; Oa = a; Ob = b
    Ogh = _gauss_hermite_nodes(30); Ogh[2, .] = Ogh[2, .]/sqrt(pi())
    m = st_matrix("bml")'; P = rows(m); A = I(P); A[P, P] = 1/m[P]; m[P] = ln(m[P])
    D = indmh(&rilp(), m, A*st_matrix("Vml")*A', S, B)
    D[., P] = exp(D[., P])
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
