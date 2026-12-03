* Common set-up of the ISLP reference runs: the parity helpers, the data cache
* (python isl_data.py writes every data set there as .dta; the chapter
* scripts write splits, folds and bootstrap draws to <cache>/draws) and three
* Mata helpers:
*   isl_poly(x, d)          R's poly(): orthogonal polynomials of degree 1..d
*   isl_bspline(x, t, k)    B-spline basis of degree k on the full knot vector t
*   isl_q7(x, p)            quantile of type 7 (NumPy's default, linear)
version 18
set more off
set maxvar 10000
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env ISLP_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/islp-data"
global isl "`cache'"
mata:
mata clear
// Gram-Schmidt residuals of the powers of x - mean(x), scaled to unit length:
// the columns Q diag(R) of R's poly() (the same signs).
real matrix isl_poly(real colvector x, real scalar d)
{
    real matrix Z
    real colvector xc, v
    real scalar k, j
    xc = x :- mean(x)
    Z = J(rows(x), d + 1, 1)
    for (k = 1; k <= d; k++) {
        v = xc :^ k
        for (j = 1; j <= k; j++) v = v - Z[., j] * (Z[., j]' * v) / (Z[., j]' * Z[., j])
        Z[., k + 1] = v
    }
    Z = Z[|1, 2 \ ., d + 1|]
    for (k = 1; k <= d; k++) Z[., k] = Z[., k] / sqrt(Z[., k]' * Z[., k])
    return(Z)
}
// Cox-de Boor recursion; the right end of the last interval is closed
real matrix isl_bspline(real colvector x, real rowvector t, real scalar k)
{
    real matrix B, Bn
    real scalar m, j, d, hi, i
    real colvector a, b
    m = cols(t)
    hi = t[m]
    B = J(rows(x), m - 1, 0)
    for (j = 1; j <= m - 1; j++) B[., j] = (x :>= t[j]) :& (x :< t[j + 1])
    for (i = 1; i <= rows(x); i++) {
        if (x[i] == hi) {
            B[i, .] = J(1, m - 1, 0)
            for (j = m - 1; j >= 1; j--) {
                if (t[j] < t[j + 1]) {
                    B[i, j] = 1
                    break
                }
            }
        }
    }
    for (d = 1; d <= k; d++) {
        Bn = J(rows(x), m - 1 - d, 0)
        for (j = 1; j <= m - 1 - d; j++) {
            a = (t[j + d] > t[j]) ? (x :- t[j]) / (t[j + d] - t[j]) : J(rows(x), 1, 0)
            b = (t[j + d + 1] > t[j + 1]) ? (t[j + d + 1] :- x) / (t[j + d + 1] - t[j + 1]) : J(rows(x), 1, 0)
            Bn[., j] = a :* B[., j] + b :* B[., j + 1]
        }
        B = Bn
    }
    return(B)
}
real scalar isl_q7(real colvector x, real scalar p)
{
    real colvector s
    real scalar h, lo
    s = sort(x, 1)
    h = (rows(s) - 1) * p + 1
    lo = floor(h)
    if (lo >= rows(s)) return(s[rows(s)])
    return(s[lo] + (h - lo) * (s[lo + 1] - s[lo]))
}
// put the columns of M into new double variables stub1, stub2, ...
void isl_store(real matrix M, string scalar stub, | string scalar touse)
{
    real scalar j
    real matrix V
    for (j = 1; j <= cols(M); j++) (void) st_addvar("double", stub + strofreal(j))
    if (args() == 3) st_view(V, ., stub + "1-" + stub + strofreal(cols(M)), touse)
    else st_view(V, ., stub + "1-" + stub + strofreal(cols(M)))
    V[., .] = M
}
end
