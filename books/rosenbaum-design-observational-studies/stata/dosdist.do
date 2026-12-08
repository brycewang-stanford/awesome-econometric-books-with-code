* Mata versions of the DOS2 distance builders (original/R/mahal.R, smahal.R,
* addcaliper.R, fine.R, addalmostexact.R), treated x control, rows and
* columns in the data's order. Run once per session: do dosdist.do
mata:
mata clear
real matrix dos_mahal(real colvector z, real matrix X)
{
    real matrix iV, Xt, Xc, D
    real scalar i, j
    iV = pinv(variance(X))
    Xt = select(X, z :== 1); Xc = select(X, z :== 0)
    D = J(rows(Xt), rows(Xc), .)
    for (i = 1; i <= rows(Xt); i++) {
        for (j = 1; j <= rows(Xc); j++) {
            D[i, j] = (Xt[i, .] - Xc[j, .]) * iV * (Xt[i, .] - Xc[j, .])'
        }
    }
    return(D)
}
// R: X[, j] <- rank(X[, j]) (average ranks), covariance rescaled so that every
// column has the variance of untied ranks, var(1:n) = n(n+1)/12
real matrix dos_smahal(real colvector z, real matrix R)
{
    real matrix V, iV, Xt, Xc, D
    real colvector rat
    real scalar n, i, j
    n = rows(R)
    V = variance(R)
    rat = sqrt((n * (n + 1) / 12) :/ diagonal(V))
    V = diag(rat) * V * diag(rat)
    iV = pinv(V)
    Xt = select(R, z :== 1); Xc = select(R, z :== 0)
    D = J(rows(Xt), rows(Xc), .)
    for (i = 1; i <= rows(Xt); i++) {
        for (j = 1; j <= rows(Xc); j++) {
            D[i, j] = (Xt[i, .] - Xc[j, .]) * iV * (Xt[i, .] - Xc[j, .])'
        }
    }
    return(D)
}
real matrix dos_addcaliper(real matrix D, real colvector z, real colvector p,
                           real scalar caliper, real scalar penalty)
{
    real colvector pt, pc
    real matrix A
    real scalar sdp
    sdp = sqrt(variance(p))
    pt = select(p, z :== 1); pc = select(p, z :== 0)
    A = abs(pt * J(1, rows(pc), 1) - J(rows(pt), 1, 1) * pc')
    A = (A :- caliper * sdp) :* (A :> caliper * sdp)
    return(D + A * penalty)
}
real matrix dos_addalmostexact(real matrix D, real colvector z, real colvector f, real scalar mult)
{
    real colvector ft, fc
    ft = select(f, z :== 1); fc = select(f, z :== 0)
    return(D + ((ft * J(1, rows(fc), 1)) :!= (J(rows(ft), 1, 1) * fc')) * mult * max(D))
}
real matrix dos_fine(real matrix D, real colvector z, real colvector f, real scalar mult)
{
    real colvector lev, ft, fc, who
    real scalar pen, j, k, rem
    real matrix out
    pen = mult * max(D)
    lev = uniqrows(f)
    ft = select(f, z :== 1); fc = select(f, z :== 0)
    out = D
    for (j = 1; j <= rows(lev); j++) {
        rem = sum(fc :== lev[j]) - sum(ft :== lev[j])
        who = (fc :!= lev[j]) * pen
        for (k = 1; k <= rem; k++) out = out \ who'
    }
    return(out)
}
end
