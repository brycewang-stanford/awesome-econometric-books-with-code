* Common set-up of the reference runs: the parity helpers, the data cache and
* the Mata functions for the spatial statistics (adapted from
* books/rey-geographic-data-science/stata/gds_setup.do).
*
* The chapter scripts (python chNN_*.py) write each data set and each spatial
* weights matrix to $ASDAR_CACHE/stata/ (default ~/.cache/asdar-data/stata), the
* weights as an edge list i,j,w. Stata reads them, so both programs use the
* identical W; Stata computes every statistic itself.
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env ASDAR_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/asdar-data"
global asdar "`cache'/stata"

capture program drop asdar_readw
program define asdar_readw
    * asdar_readw <stem> <n> <mata name>: the edge list $asdar/<stem>.csv as a dense n x n Mata matrix
    args stem n name
    preserve
    quietly import delimited using "$asdar/`stem'.csv", clear asdouble
    mata: `name' = asdar_dense(st_data(., ("i", "j", "w")), `n')
    restore
end

capture program drop asdar_spmat
program define asdar_spmat
    * asdar_spmat <spmatrix name> <mata name>: a Mata matrix as an spmatrix for the spset data in memory
    args sname mname
    mata: st_local("n", strofreal(rows(`mname')))
    capture drop _asdar_id
    quietly generate long _asdar_id = _n
    capture spset, clear
    quietly spset _asdar_id
    mata: _asdar_ids = st_data(., "_asdar_id")
    spmatrix spfrommata `sname' = `mname' _asdar_ids, normalize(none) replace
end

mata:
real matrix asdar_dense(real matrix E, real scalar n)
{
    real matrix W
    real scalar k
    W = J(n, n, 0)
    for (k = 1; k <= rows(E); k++) W[E[k, 1], E[k, 2]] = E[k, 3]
    return(W)
}

real matrix asdar_rowstd(real matrix W)
{
    real colvector s
    s = rowsum(W)
    s = s + (s :== 0)
    return(W :/ s)
}

// Moran's I (Cliff and Ord): (I, E[I], Var[I] under normality, Var[I] under randomisation)
real rowvector asdar_moran(real colvector y, real matrix W)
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

// Moran's I of regression residuals with Cliff and Ord's exact moments: (I, E[I], Var[I]),
// E[I] = n/S0 tr(MW)/(n-k), Var[I] = (n/S0)^2 [tr(MWMW') + tr(MWMW) + tr(MW)^2] / ((n-k)(n-k+2)) - E[I]^2
// with M = I - X (X'X)^-1 X' (spdep::lm.morantest)
real rowvector asdar_moran_resid(real colvector e, real matrix X, real matrix W)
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
    VI = (n / S0)^2 * (sum(MWM :* W) + sum(MW :* MW') + t^2) / ((n - k) * (n - k + 2)) - EI^2
    return((I, EI, VI))
}

// Asymptotic covariance of the ML spatial lag model y = rho W y + X b + e from the
// analytical information matrix (Anselin 1988; spatialreg::lagsarlm): order (b, rho)
real matrix asdar_lag_vce(real colvector y, real matrix X, real matrix W, real scalar rho, real colvector b)
{
    real scalar n, k, s2
    real matrix WA, Info
    real colvector e, WXb
    n = rows(y); k = cols(X)
    e = y - rho * (W * y) - X * b
    s2 = (e' * e) / n
    WA = W * luinv(I(n) - rho * W)
    WXb = WA * (X * b)
    Info = J(k + 2, k + 2, 0)
    Info[1..k, 1..k] = X' * X / s2
    Info[1..k, k + 1] = X' * WXb / s2
    Info[k + 1, 1..k] = Info[1..k, k + 1]'
    Info[k + 1, k + 1] = sum(WA :* WA') + sum(WA :* WA) + (WXb' * WXb) / s2
    Info[k + 1, k + 2] = trace(WA) / s2
    Info[k + 2, k + 1] = Info[k + 1, k + 2]
    Info[k + 2, k + 2] = n / (2 * s2^2)
    return(luinv(Info)[1..k + 1, 1..k + 1])
}

// Asymptotic covariance of the ML spatial error model y = X b + u, u = lambda W u + e
// (Anselin 1988; spatialreg::errorsarlm): order (b, lambda); b and (lambda, sigma2) are
// orthogonal in the information matrix
real matrix asdar_err_vce(real colvector y, real matrix X, real matrix W, real scalar lam, real colvector b)
{
    real scalar n, k, s2
    real matrix Bm, WB, V, Info
    real colvector e
    n = rows(y); k = cols(X)
    Bm = I(n) - lam * W
    e = Bm * (y - X * b)
    s2 = (e' * e) / n
    WB = W * luinv(Bm)
    Info = (sum(WB :* WB') + sum(WB :* WB), trace(WB) / s2 \ trace(WB) / s2, n / (2 * s2^2))
    V = J(k + 1, k + 1, 0)
    V[1..k, 1..k] = s2 * invsym((Bm * X)' * (Bm * X))
    V[k + 1, k + 1] = luinv(Info)[1, 1]
    return(V)
}

// Lagrange multiplier tests of an OLS fit (Anselin et al. 1996):
// (LM error, LM lag, robust LM error, robust LM lag, SARMA)
real rowvector asdar_lm(real colvector y, real matrix X, real matrix W)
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
real scalar asdar_moran_psim(real colvector y, real matrix W, real scalar R)
{
    real scalar I, r, larger
    real colvector sims
    I = asdar_moran(y, W)[1]
    sims = J(R, 1, .)
    for (r = 1; r <= R; r++) sims[r] = asdar_moran(jumble(y), W)[1]
    larger = sum(sims :>= I)
    if (R - larger < larger) larger = R - larger
    return((larger + 1) / (R + 1))
}

// k nearest neighbours of the points (rows of xy), as a 0/1 matrix
real matrix asdar_knn(real matrix xy, real scalar k)
{
    real scalar n, i, j
    real matrix M
    real colvector d, o
    n = rows(xy)
    M = J(n, n, 0)
    for (i = 1; i <= n; i++) {
        d = sqrt((xy[., 1] :- xy[i, 1]):^2 + (xy[., 2] :- xy[i, 2]):^2)
        d[i] = .
        o = order(d, 1)
        for (j = 1; j <= k; j++) M[i, o[j]] = 1
    }
    return(M)
}

// distances between the points (rows of xy)
real matrix asdar_dist(real matrix xy)
{
    real scalar n, i
    real matrix D
    n = rows(xy)
    D = J(n, n, 0)
    for (i = 1; i <= n; i++) D[i, .] = sqrt((xy[., 1] :- xy[i, 1]):^2 + (xy[., 2] :- xy[i, 2]):^2)'
    return(D)
}

// local Moran I_i as spdep::localmoran defines it: z_i (W z)_i / (z'z / n)
real colvector asdar_localmoran(real colvector y, real matrix W)
{
    real colvector z
    z = y :- mean(y)
    return(rows(y) * z :* (W * z) / (z' * z))
}
end

capture program drop asdar_post
program define asdar_post, eclass
    * asdar_post <b> <V> <N>: post a coefficient vector and its covariance (Stata matrices)
    args b V N
    ereturn post `b' `V', obs(`N')
end

capture program drop pasy
program define pasy
    * pasy <id> <id of the spatial parameter> <names>: post the b and V of Mata (bA, VA), with
    * the last element the spatial parameter, and export them as two examples
    args id idsp
    macro shift 2
    local names `*'
    local k : word count `names'
    tempname b V b1 V1
    mata: st_matrix("`b'", bA[1..`k']'); st_matrix("`V'", VA[1..`k', 1..`k'])
    mata: st_matrix("`b1'", bA[`k' + 1]); st_matrix("`V1'", VA[`k' + 1, `k' + 1])
    matrix colnames `b' = `names'
    matrix colnames `V' = `names'
    matrix rownames `V' = `names'
    matrix colnames `b1' = spatial
    matrix colnames `V1' = spatial
    matrix rownames `V1' = spatial
    local N = e(N)
    asdar_post `b' `V' `N'
    pex `id'
    asdar_post `b1' `V1' `N'
    pex `idsp'
end

capture program drop pexsp
program define pexsp
    * pexsp <id> <term>: one coefficient (as [W]Z or [W]e.Z), exported under the name spatial
    args id term
    file write pfile "`id',spatial," %21.0g (_b[`term']) "," %21.0g (_se[`term']) _n
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end

capture program drop pexd
program define pexd
    * pexd <id>: the coefficients of the Durbin models (spregress ... ivarlag(W: ...)):
    * the first equation, then the lagged regressors of equation W as W_<name>;
    * the spatial parameter of equation W (Z or e.Z) is left to pex ..., eq(W)
    syntax name(name=id)
    tempname b V
    matrix `b' = e(b)
    matrix `V' = e(V)
    local names : colnames `b'
    local eqs   : coleq `b'
    local eq1 : word 1 of `eqs'
    local k = colsof(`b')
    forvalues j = 1/`k' {
        local nm : word `j' of `names'
        local e  : word `j' of `eqs'
        if "`e'" == "W" & strpos("`nm'", "Z") == 0 local nm W_`nm'
        else if "`e'" != "`eq1'" continue
        file write pfile "`id',`nm'," %21.0g (`b'[1, `j']) "," %21.0g (sqrt(`V'[`j', `j'])) _n
    }
    file write pfile "`id',_N," %21.0g (e(N)) "," _n
end
