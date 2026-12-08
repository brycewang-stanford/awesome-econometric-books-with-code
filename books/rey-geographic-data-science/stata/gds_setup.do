* Common set-up of the reference runs: the parity helpers, the data cache and
* the Mata functions for the spatial statistics.
*
* The chapter scripts (python chNN_*.py) write each data set and each spatial
* weights matrix to $GDS_CACHE/stata/ (default ~/.cache/gds-data/stata), the
* weights as an edge list i,j,w. Stata reads them, so both programs use the
* identical W; Stata computes every statistic itself.
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env GDS_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/gds-data"
global gds "`cache'/stata"

capture program drop gds_readw
program define gds_readw
    * gds_readw <stem> <n> <mata name>: the edge list $gds/<stem>.csv as a dense n x n Mata matrix
    args stem n name
    preserve
    quietly import delimited using "$gds/`stem'.csv", clear asdouble
    mata: `name' = gds_dense(st_data(., ("i", "j", "w")), `n')
    restore
end

capture program drop gds_spmat
program define gds_spmat
    * gds_spmat <spmatrix name> <mata name>: a Mata matrix as an spmatrix for the spset data in memory
    args sname mname
    mata: st_local("n", strofreal(rows(`mname')))
    capture drop _gds_id
    quietly generate long _gds_id = _n
    capture spset, clear
    quietly spset _gds_id
    mata: _gds_ids = st_data(., "_gds_id")
    spmatrix spfrommata `sname' = `mname' _gds_ids, normalize(none) replace
end

mata:
real matrix gds_dense(real matrix E, real scalar n)
{
    real matrix W
    real scalar k
    W = J(n, n, 0)
    for (k = 1; k <= rows(E); k++) W[E[k, 1], E[k, 2]] = E[k, 3]
    return(W)
}

real matrix gds_rowstd(real matrix W)
{
    real colvector s
    s = rowsum(W)
    s = s + (s :== 0)
    return(W :/ s)
}

// Moran's I (Cliff and Ord): (I, E[I], Var[I] under normality, Var[I] under randomisation)
real rowvector gds_moran(real colvector y, real matrix W)
{
    real scalar n, S0, S1, S2, I, EI, Vn, Vr, k
    real colvector z
    n = rows(y)
    z = y :- mean(y)
    S0 = sum(W)
    S1 = 0.5 * sum((W + W'):^2)
    S2 = sum((rowsum(W) + colsum(W)'):^2)
    I = n / S0 * (z' * W * z) / (z' * z)
    EI = -1 / (n - 1)
    Vn = (n^2 * S1 - n * S2 + 3 * S0^2) / ((n^2 - 1) * S0^2) - EI^2
    k = (sum(z:^4) / n) / (sum(z:^2) / n)^2
    Vr = (n * ((n^2 - 3 * n + 3) * S1 - n * S2 + 3 * S0^2)
          - k * ((n^2 - n) * S1 - 2 * n * S2 + 6 * S0^2)) / ((n - 1) * (n - 2) * (n - 3) * S0^2) - EI^2
    return((I, EI, Vn, Vr))
}

// Moran's I of regression residuals with Cliff and Ord's exact moments: (I, E[I], Var[I])
// tr(MW MW') = sum((MW):^2) and tr(MW MW) = sum(MW :* (MW)'), with MW = W - X (X'X)^-1 X'W
real rowvector gds_moran_resid(real colvector e, real matrix X, real matrix W)
{
    real scalar n, k, S0, I, EI, VI, t
    real matrix MW, MWM, XXi
    n = rows(e)
    k = cols(X)
    S0 = sum(W)
    XXi = invsym(X' * X)
    MW = W - X * (XXi * (X' * W))
    MWM = MW - ((MW * X) * XXi) * X'
    t = trace(MW)
    I = n / S0 * (e' * W * e) / (e' * e)
    EI = n / S0 * t / (n - k)
    // Cliff and Ord: tr(MWMW') + tr(MWMW) + tr(MW)^2; sum(MWM :* W) = tr(MWMW')
    VI = (n / S0)^2 * (sum(MWM :* W) + sum(MW :* MW') + t^2) / ((n - k) * (n - k + 2)) - EI^2
    return((I, EI, VI))
}

// Lagrange multiplier tests of an OLS fit (Anselin et al. 1996):
// (LM error, LM lag, robust LM error, robust LM lag, SARMA)
real rowvector gds_lm(real colvector y, real matrix X, real matrix W)
{
    real scalar n, s2, T, nJ, de, dl, rle, rll
    real colvector b, e, WXb, MWXb
    n = rows(y)
    b = invsym(X' * X) * (X' * y)
    e = y - X * b
    s2 = (e' * e) / n
    T = sum(W:^2) + sum(W :* W')
    WXb = W * (X * b)
    MWXb = WXb - X * (invsym(X' * X) * (X' * WXb))
    nJ = (WXb' * MWXb + T * s2) / s2
    de = (e' * W * e) / s2
    dl = (e' * W * y) / s2
    rle = (de - T / nJ * dl)^2 / (T - T^2 / nJ)
    rll = (dl - de)^2 / (nJ - T)
    return((de^2 / T, dl^2 / nJ, rle, rll, rle + dl^2 / nJ))
}

// Moran's I permutation pseudo p-value (one-sided toward the observed side, as esda)
real scalar gds_moran_psim(real colvector y, real matrix W, real scalar R)
{
    real scalar I, r, larger
    real colvector sims
    I = gds_moran(y, W)[1]
    sims = J(R, 1, .)
    for (r = 1; r <= R; r++) sims[r] = gds_moran(jumble(y), W)[1]
    larger = sum(sims :>= I)
    if (R - larger < larger) larger = R - larger
    return((larger + 1) / (R + 1))
}

// Geary's C: (C, E[C], Var[C] under normality, Var[C] under randomisation)
real rowvector gds_geary(real colvector y, real matrix W)
{
    real scalar n, S0, S1, S2, C, Vn, Vr, k
    real colvector z
    n = rows(y)
    z = y :- mean(y)
    S0 = sum(W)
    S1 = 0.5 * sum((W + W'):^2)
    S2 = sum((rowsum(W) + colsum(W)'):^2)
    C = (n - 1) * sum(W :* ((y * J(1, n, 1) - J(n, 1, 1) * y'):^2)) / (2 * S0 * (z' * z))
    k = (sum(z:^4) / n) / (sum(z:^2) / n)^2
    Vn = ((2 * S1 + S2) * (n - 1) - 4 * S0^2) / (2 * (n + 1) * S0^2)
    Vr = ((n - 1) * S1 * (n^2 - 3 * n + 3 - (n - 1) * k)
          - 0.25 * (n - 1) * S2 * (n^2 + 3 * n - 6 - (n^2 - n + 2) * k)
          + S0^2 * (n^2 - 3 - (n - 1)^2 * k)) / (n * (n - 2) * (n - 3) * S0^2)
    return((C, 1, Vn, Vr))
}

// Getis and Ord global G: (G, E[G], Var[G])
real rowvector gds_getis(real colvector y, real matrix W)
{
    real scalar n, S0, S1, S2, G, EG, m1, m2, m3, m4, b0, b1, b2, b3, b4, EG2
    n = rows(y)
    S0 = sum(W)
    S1 = 0.5 * sum((W + W'):^2)
    S2 = sum((rowsum(W) + colsum(W)'):^2)
    G = (y' * W * y) / (sum(y)^2 - sum(y:^2))
    EG = S0 / (n * (n - 1))
    m1 = sum(y); m2 = sum(y:^2); m3 = sum(y:^3); m4 = sum(y:^4)
    b0 = (n^2 - 3 * n + 3) * S1 - n * S2 + 3 * S0^2
    b1 = -((n^2 - n) * S1 - 2 * n * S2 + 6 * S0^2)
    b2 = -(2 * n * S1 - (n + 3) * S2 + 6 * S0^2)
    b3 = 4 * (n - 1) * S1 - 2 * (n + 1) * S2 + 8 * S0^2
    b4 = S1 - S2 + S0^2
    EG2 = (b0 * m2^2 + b1 * m4 + b2 * m1^2 * m2 + b3 * m1 * m3 + b4 * m1^4) /
          ((m1^2 - m2)^2 * n * (n - 1) * (n - 2) * (n - 3))
    return((G, EG, EG2 - EG^2))
}

// Join counts of a 0/1 variable: (BB, WW, BW, J)
real rowvector gds_joins(real colvector y, real matrix W)
{
    return((0.5 * y' * W * y, 0.5 * (1 :- y)' * W * (1 :- y),
            0.5 * sum(W :* abs(y * J(1, rows(y), 1) - J(rows(y), 1, 1) * y')), 0.5 * sum(W)))
}

// Local Moran I_i as esda defines it: (n - 1) z_i (W z)_i / sum z^2
real colvector gds_lisa(real colvector y, real matrix W)
{
    real colvector z
    z = y :- mean(y)
    return((rows(y) - 1) * z :* (W * z) / (z' * z))
}

// Local G_i (star = 0) and G_i* (star = 1) z-values, Ord and Getis (1995)
real colvector gds_localg(real colvector y, real matrix W0, real scalar star)
{
    real scalar n
    real matrix W
    real colvector Wi, S1i, mi, vi
    n = rows(y)
    W = W0
    if (star) _diag(W, 1)
    Wi = rowsum(W)
    S1i = rowsum(W:^2)
    if (star) {
        mi = J(n, 1, mean(y))
        vi = J(n, 1, sum(y:^2) / n - mean(y)^2)
        return((W * y - Wi :* mi) :/ (sqrt(vi) :* sqrt((n * S1i - Wi:^2) / (n - 1))))
    }
    mi = (sum(y) :- y) / (n - 1)
    vi = (sum(y:^2) :- y:^2) / (n - 1) - mi:^2
    return((W * y - Wi :* mi) :/ (sqrt(vi) :* sqrt(((n - 1) * S1i - Wi:^2) / (n - 2))))
}
end
