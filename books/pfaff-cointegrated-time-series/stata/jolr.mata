* jolr.mata -- Johansen's closed-form LR tests of restrictions on the
* cointegrating vectors (urca blrtest and bh5lrtest), for the reference run
* of ch08.do. Unrestricted constant, k-1 lagged differences.
mata:
mata clear
// R0, R1: residuals of the differences and of the lagged levels on the lagged
// differences and a constant (the reduced-rank regression of Johansen)
void jo_moments(string scalar dy, string scalar ly, string scalar z,
                real matrix S00, real matrix S01, real matrix S11, real scalar T)
{
    real matrix D, L, Z, R0, R1
    D = st_data(., dy, "touse")
    L = st_data(., ly, "touse")
    Z = (st_data(., z, "touse"), J(rows(D), 1, 1))
    R0 = D - Z * qrsolve(Z, D)
    R1 = L - Z * qrsolve(Z, L)
    T = rows(D)
    S00 = R0' R0 / T
    S01 = R0' R1 / T
    S11 = R1' R1 / T
}
real colvector jo_eig(real matrix S00, real matrix S01, real matrix S11)
{
    real matrix M, X
    real rowvector l
    M = luinv(S11) * S01' * luinv(S00) * S01
    X = .
    l = .
    eigensystem(M, X, l)
    return(sort(Re(l)', -1))
}
// blrtest: beta = H phi
real rowvector jo_blr(real matrix S00, real matrix S01, real matrix S11, real scalar T,
                      real matrix H, real scalar r)
{
    real colvector l, lr
    real scalar chi2
    l = jo_eig(S00, S01, S11)
    lr = jo_eig(S00, S01 * H, H' S11 * H)
    chi2 = T * sum(ln(1 :- lr[1..r]) - ln(1 :- l[1..r]))
    return((chi2, r * (rows(H) - cols(H))))
}
real matrix nullspace(real matrix A)
{
    // orthonormal basis of the space orthogonal to the rows of A
    real matrix P, X
    real rowvector L
    P = I(cols(A)) - A' * luinv(A * A') * A
    X = .
    L = .
    symeigensystem(P, X, L)
    return(select(X, L :> 0.5))
}
// bh5lrtest: beta = (b, psi), b known (K x r1)
real rowvector jo_bh5(real matrix S00, real matrix S01, real matrix S11, real scalar T,
                      real matrix b, real scalar r)
{
    real colvector l, rr
    real matrix Sbb, S00b, S01b, S11b, bp
    real scalar r1, ll_u, ll_r
    r1 = cols(b)
    l = jo_eig(S00, S01, S11)
    Sbb = b' S11 * b
    S00b = S00 - S01 * b * luinv(Sbb) * b' S01'
    S01b = S01 - S01 * b * luinv(Sbb) * b' S11
    S11b = S11 - S11 * b * luinv(Sbb) * b' S11
    bp = nullspace(b')
    rr = jo_eig(S00b, S01b * bp, bp' S11b * bp)
    ll_u = ln(det(S00)) + sum(ln(1 :- l[1..r]))
    ll_r = ln(det(S00b)) + (r > r1 ? sum(ln(1 :- rr[1..r-r1])) : 0)
    return((T * (ll_r - ll_u), r1 * (rows(b) - r)))
}
end
