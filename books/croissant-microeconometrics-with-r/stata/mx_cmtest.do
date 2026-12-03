* Conditional moment tests of a probit or a tobit (left-censored at 0),
* as micsr::cmtest computes them (Skeels and Vella 1999, eq. 2.13).
* Stata has no command for them. The moments use the full conditional
* expectations of the powers of the latent error; the parameters are
* (b, sigma); the scores are analytic; the Hessian H and the derivatives
* W of the summed moments are central differences.
*   cm_stat(model, th, y, X, test, opg)
*   model "probit" or "tobit"; th = (b \ sigma) for the tobit; X holds
*   the constant in its last column; test "norm", "skew", "kurt" or "het".
mata:

real matrix cm_mom(string scalar model, real colvector th, real colvector y,
                   real matrix X, string scalar test)
{
    real scalar k, s
    real colvector xb, q, psi, cen, e, a, r, m1, m2, m3, m4
    k = cols(X)
    xb = X*th[1..k]
    if (model == "probit") {
        q = 2*y :- 1
        psi = q:*normalden(xb):/normal(q:*xb)
        m2 = 1 :- xb:*psi                   // E(eps^2 | y)
        m3 = (2 :+ xb:^2):*psi               // E(eps^3 | y)
        m4 = 3 :- (3*xb + xb:^3):*psi         // E(eps^4 | y)
        s = 1
    }
    else {
        s = th[k+1]
        cen = (y :<= 0)
        e = y - xb
        a = -xb
        r = normalden(a/s):/normal(a/s)
        // eps < a: E(eps^j) = (j-1) s^2 E(eps^(j-2)) - s a^(j-1) r
        m1 = -s*r
        m2 = s^2 :- s*a:*r
        m3 = 2*s^2*m1 - s*a:^2:*r
        m4 = 3*s^2*m2 - s*a:^3:*r
        m2 = cen:*m2 + (1:-cen):*e:^2
        m3 = cen:*m3 + (1:-cen):*e:^3
        m4 = cen:*m4 + (1:-cen):*e:^4
    }
    if (test == "het") return((m2 :- s^2):*X[., 1..k-1])
    if (test == "skew") return(m3)
    if (test == "kurt") return(m4 :- 3*s^4)
    return((m3, m4 :- 3*s^4))
}

real matrix cm_sc(string scalar model, real colvector th, real colvector y, real matrix X)
{
    real scalar k, s
    real colvector xb, q, cen, z, c, l
    k = cols(X)
    xb = X*th[1..k]
    if (model == "probit") {
        q = 2*y :- 1
        return((q:*normalden(xb):/normal(q:*xb)):*X)
    }
    s = th[k+1]
    cen = (y :<= 0)
    z = (y - xb)/s
    c = -xb/s
    l = normalden(c):/normal(c)
    return((((1:-cen):*z - cen:*l)/s):*X, ((1:-cen):*(z:^2 :- 1) - cen:*l:*c)/s)
}

real scalar cm_stat(string scalar model, real colvector th, real colvector y,
                    real matrix X, string scalar test, real scalar opg)
{
    real matrix G, M, H, W, A
    real colvector m, d
    real scalar j, h
    G = cm_sc(model, th, y, X)
    M = cm_mom(model, th, y, X, test)
    m = colsum(M)'
    if (opg) A = M - G*invsym(cross(G, G))*cross(G, M)
    else {
        H = J(rows(th), rows(th), .)
        W = J(cols(M), rows(th), .)
        for (j = 1; j <= rows(th); j++) {
            h = 1e-5*max((abs(th[j]), 1))
            d = J(rows(th), 1, 0)
            d[j] = h
            H[., j] = (colsum(cm_sc(model, th + d, y, X)) - colsum(cm_sc(model, th - d, y, X)))'/(2*h)
            W[., j] = (colsum(cm_mom(model, th + d, y, X, test)) - colsum(cm_mom(model, th - d, y, X, test)))'/(2*h)
        }
        A = M - G*luinv(H)*W'
    }
    return(m'*invsym(cross(A, A))*m)
}
end
