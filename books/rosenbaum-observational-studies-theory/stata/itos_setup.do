* Common set-up of the reference runs for Rosenbaum, An Introduction to the
* Theory of Observational Studies: the parity helpers, the data cache
* (python itos_data.py downloads the data and writes CSV copies there) and a
* Mata port of the computations of the author's R packages iTOS 1.0.3,
* weightedRank 0.7.2 and sensitivitymv (truncatedP), written from their
* R sources in ../original/ (wgtRank.R, dwgtRank.R, wgtRanktt.R, wgtRankC.R,
* ef2C.R, noether.R, amplify.R, evalBal.R, addMahal.R, ...).  Stata has no
* command for these sensitivity analyses; the Mata code below is the
* independent reference that StatsPAI is checked against.
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env ITOS_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/itos-data"
global csv "`cache'/csv"
global derived "`cache'/derived"

capture mata: mata drop itos_*()
mata:
mata set matastrict off

// average ranks (ties share the mean rank) of a column vector
real colvector itos_rank(real colvector x)
{
    real scalar n, i
    real colvector r
    n = rows(x)
    r = J(n, 1, .)
    for (i = 1; i <= n; i++) r[i] = sum(x :< x[i]) + (sum(x :== x[i]) + 1) / 2
    return(r)
}

// within-row ranks: average ranks, or the lowest rank of a tie (min = 1)
real matrix itos_rowrank(real matrix y, real scalar minrank)
{
    real scalar i, j, k
    real matrix r
    r = J(rows(y), cols(y), .)
    for (i = 1; i <= rows(y); i++) {
        for (j = 1; j <= cols(y); j++) {
            k = sum(y[i, .] :< y[i, j])
            if (minrank) r[i, j] = k + 1
            else r[i, j] = k + (sum(y[i, .] :== y[i, j]) + 1) / 2
        }
    }
    return(r)
}

// multrnksU of weightedRank: U-statistic block weights, scaled to max 1
real colvector itos_uweight(real colvector p, real scalar m, real scalar m1, real scalar m2)
{
    real scalar l
    real colvector q
    q = J(rows(p), 1, 0)
    for (l = m1; l <= m2; l++) q = q + l * comb(m, l) * (p :^ (l - 1)) :* ((1 :- p) :^ (m - l))
    return(q / max(q))
}

// block weights phi(rank(dispersion)/I) for a named phi
real colvector itos_phi(real colvector disp, string scalar phi)
{
    real colvector p
    p = itos_rank(disp) / rows(disp)
    if (phi == "wilc")  return(J(rows(p), 1, 1))
    if (phi == "quade") return(p / max(p))
    if (phi == "u868")  return(itos_uweight(p, 8, 6, 8))
    if (phi == "u878")  return(itos_uweight(p, 8, 7, 8))
    if (phi == "u888")  return(itos_uweight(p, 8, 8, 8))
    if (phi == "brown") return(((p :>= .333) + (p :>= .667)) / 2)
    _error(3498, "unknown phi " + phi)
}

// separable1kA: per-row largest null expectation and, among ties, the
// largest variance, over the allocations "j lowest scores have u = 0"
void itos_separable(real matrix sc, real scalar gamma, real colvector maxmu, real colvector maxsig2)
{
    real scalar n, m, i, j
    real matrix o
    real rowvector pr
    real colvector mu, s2
    n = rows(sc); m = cols(sc)
    o = J(n, m, .)
    for (i = 1; i <= n; i++) o[i, .] = sort(sc[i, .]', 1)'
    maxmu = J(n, 1, -1e300); maxsig2 = J(n, 1, -1e300)
    for (j = 1; j <= m - 1; j++) {
        pr = (J(1, j, 1), J(1, m - j, gamma)) / (j + (m - j) * gamma)
        mu = o * pr'
        s2 = (o :* o) * pr' - mu :* mu
        for (i = 1; i <= n; i++) {
            if (mu[i] > maxmu[i]) {
                maxmu[i] = mu[i]; maxsig2[i] = s2[i]
            }
            else if (mu[i] == maxmu[i]) maxsig2[i] = max((s2[i], maxsig2[i]))
        }
    }
}

// dwgtRank / wgtRank: treated in column 1.  w = block weights.  scores:
// empty for average within-block ranks, else J scores of the lowest rank.
// Returns (pval, deviate, statistic, expectation, variance) on the scale of
// sums over blocks (StatsPAI's scale; R reports means, i.e. / I and / I^2).
real rowvector itos_wr(real matrix y, real colvector w, real scalar gamma, real rowvector scores, real scalar less)
{
    real matrix rky, low
    real colvector maxmu, maxsig2
    real scalar ts, ex, va, dev, i, j
    if (cols(scores) == 0) rky = itos_rowrank(y, 0)
    else {
        low = itos_rowrank(y, 1)
        rky = J(rows(y), cols(y), .)
        for (i = 1; i <= rows(y); i++) for (j = 1; j <= cols(y); j++) rky[i, j] = scores[low[i, j]]
    }
    if (less) rky = -rky
    itos_separable(rky, gamma, maxmu, maxsig2)
    ts = sum(rky[., 1] :* w)
    ex = sum(maxmu :* w)
    va = sum(maxsig2 :* w :* w)
    dev = (ts - ex) / sqrt(va)
    if (less) return((normal(-dev), -dev, -ts, -ex, va))
    return((normal(-dev), dev, ts, ex, va))
}

real colvector itos_range(real matrix y) return(rowmax(y) - rowmin(y))
real colvector itos_gap(real matrix y)
{
    return(rowmax(y) - (rowsum(y) - rowmax(y)) / (cols(y) - 1))
}

// wgtRank with a named phi (dispersion = range)
real rowvector itos_wgtrank(real matrix y, string scalar phi, real scalar gamma)
{
    return(itos_wr(y, itos_phi(itos_range(y), phi), gamma, J(1, 0, .), 0))
}

// dwgtRank(y, gamma, m, m1, m2, alternative, scores, range)
real rowvector itos_dwgtrank(real matrix y, real scalar gamma, real scalar m, real scalar m1,
                             real scalar m2, real scalar less, real rowvector scores, real scalar userange)
{
    real colvector disp
    disp = (userange ? itos_range(y) : itos_gap(y))
    return(itos_wr(y, itos_uweight(itos_rank(disp) / rows(y), m, m1, m2), gamma, scores, less))
}

// sensitivitymv::truncatedP (Zaykin et al. 2002)
real scalar itos_truncp(real rowvector p, real scalar trunc)
{
    real scalar w, L, pr, k, s, term1, term2
    w = 1
    for (k = 1; k <= cols(p); k++) if (p[k] <= trunc) w = w * p[k]
    L = cols(p)
    if (w > trunc) return(1)
    pr = 0
    for (k = 1; k <= L; k++) {
        term1 = 0
        if (w <= trunc^k) for (s = 0; s <= k - 1; s++) term1 = term1 + w * (k * ln(trunc) - ln(w))^s / factorial(s)
        term2 = (trunc^k) * (w > trunc^k)
        pr = pr + comb(L, k) * (1 - trunc)^(L - k) * (term1 + term2)
    }
    return(pr)
}

// ef2C: two evidence factors in blocks (treated, control 1, control 2).
// Returns (p combined, p1, p2, then pval/dev/stat/ex/var of each factor)
real rowvector itos_ef2c(real matrix y, real scalar gamma, real scalar upsilon, real scalar trunc,
                         real rowvector m, real rowvector m1, real rowvector m2,
                         real rowvector scores, real scalar userange)
{
    real rowvector f1, f2
    f1 = itos_dwgtrank(y[., (1, 2)], gamma, m[1], m1[1], m2[1], 0, J(1, 0, .), 1)
    f2 = itos_dwgtrank(y[., (3, 2, 1)], upsilon, m[2], m1[2], m2[2], 1, scores, userange)
    return((itos_truncp((f1[1], f2[1]), trunc), f1[1], f2[1], f1, f2))
}

// wgtRanktt: testing twice with two block weightings (joint p, cor12, dev1, dev2)
real rowvector itos_wgtranktt(real matrix y, string scalar phi1, string scalar phi2, real scalar gamma)
{
    real colvector w1, w2, maxmu, maxsig2
    real matrix rky
    real scalar ts1, ts2, ex1, ex2, va1, va2, c12, dev1, dev2, dmax
    w1 = itos_phi(itos_range(y), phi1)
    w2 = itos_phi(itos_range(y), phi2)
    rky = itos_rowrank(y, 0)
    itos_separable(rky, gamma, maxmu, maxsig2)
    ts1 = sum(rky[., 1] :* w1); ts2 = sum(rky[., 1] :* w2)
    ex1 = sum(maxmu :* w1);     ex2 = sum(maxmu :* w2)
    va1 = sum(maxsig2 :* w1 :^ 2); va2 = sum(maxsig2 :* w2 :^ 2)
    c12 = sum(w1 :* w2 :* maxsig2) / sqrt(va1 * va2)
    dev1 = (ts1 - ex1) / sqrt(va1); dev2 = (ts2 - ex2) / sqrt(va2)
    dmax = max((dev1, dev2))
    return((1 - binormal(dmax, dmax, c12), c12, dev1, dev2))
}

// wgtRankC: the conditional test of the author's package, which passes the
// extreme individuals of each block (scores = average within-block rank
// times the block weight) to senstrat::senstrat; with one treated
// individual per block senstrat's separable bound is itos_separable on the
// block's extreme scores.  Returns (pval, deviate, blocks used, ties).
real rowvector itos_wgtrankc(real matrix y0, string scalar phi, real scalar gamma)
{
    return(itos_wgtrankcw(y0, itos_phi(rowmax(y0) - rowmin(y0), phi), gamma))
}
// the same with block weights w given (one per block, before removing the
// blocks whose responses are all equal)
real rowvector itos_wgtrankcw(real matrix y0, real colvector w0, real scalar gamma)
{
    real colvector mx, mn, rg, w, keep, maxmu, maxsig2
    real matrix y, sc, E, s
    real scalar i, ts, ex, va, dev, used, tied
    y = y0
    mx = rowmax(y); mn = rowmin(y); rg = mx - mn
    w = w0
    keep = selectindex(mx :!= mn)
    y = y[keep, .]; mx = mx[keep]; mn = mn[keep]; w = w[keep]
    sc = itos_rowrank(y, 0) :* w
    E = (y :== mx) :| (y :== mn)
    ts = 0; ex = 0; va = 0; used = 0; tied = 0
    for (i = 1; i <= rows(y); i++) {
        if (!E[i, 1]) continue
        used = used + 1
        if (sum(E[i, .]) > 2) tied = tied + 1
        s = select(sc[i, .], E[i, .])
        ts = ts + sc[i, 1]
        itos_separable(s, gamma, maxmu, maxsig2)
        ex = ex + maxmu; va = va + maxsig2
    }
    dev = (ts - ex) / sqrt(va)
    return((normal(-dev), dev, used, tied))
}

// noether(y, f, gamma): sign test on the pairs with the largest |y|
real rowvector itos_noether(real colvector y, real scalar f, real scalar gamma)
{
    real colvector ay, rk, use
    real scalar nn, tn
    ay = abs(y); rk = itos_rank(ay)
    use = (ay :> 0) :& ((rk / rows(y)) :>= f)
    nn = sum(use); tn = sum(select(y, use) :> 0)
    return((nn, tn, binomialtail(nn, tn, gamma / (1 + gamma))))
}

end

* pvec <id> <matrix> <name1> <name2> ...: the columns of a 1 x k matrix
* (filled from Mata with st_matrix) as named numbers of one example
capture program drop pvec
program define pvec
    gettoken id 0 : 0
    gettoken mat 0 : 0
    local j = 0
    foreach n of local 0 {
        local ++j
        file write pfile "`id',`n'," %21.0g (`mat'[1,`j']) ",0" _n
    }
end
