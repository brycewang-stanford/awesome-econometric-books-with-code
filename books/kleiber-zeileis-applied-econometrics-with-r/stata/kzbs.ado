*! kzbs.ado -- R's splines::bs(x, df = #) (cubic, no intercept) as Stata variables
* kzbs <var>, df(#) generate(<prefix>) [knotsif(<condition>)]
* Interior knots at the type-7 quantiles of <var> over the knotsif() sample,
* boundary knots at its range; evaluated at every observation (de Boor).
program define kzbs
    syntax varname, df(integer) GENerate(name) [knotsif(string)]
    tempvar ks
    if `"`knotsif'"' == "" gen byte `ks' = !missing(`varlist')
    else gen byte `ks' = (`knotsif') & !missing(`varlist')
    forvalues j = 1/`df' {
        quietly gen double `generate'`j' = .
    }
    mata: _kzbs("`varlist'", "`ks'", `df', "`generate'")
end

mata:
void _kzbs(string scalar v, string scalar ks, real scalar df, string scalar pre)
{
    real colvector x, xs, t, ik
    real matrix B, N
    real scalar deg, nik, n, j, h, lo, hi, i, k, nb, a, b, xi, d1, d2, w1, w2
    deg = 3
    nik = df - deg
    xs = sort(st_data(., v, ks), 1)
    n = rows(xs)
    ik = J(nik, 1, .)
    for (j = 1; j <= nik; j++) {
        h = (n - 1) * j / (nik + 1) + 1
        lo = floor(h)
        hi = min((lo + 1, n))
        ik[j] = xs[lo] + (h - lo) * (xs[hi] - xs[lo])
    }
    a = xs[1]
    b = xs[n]
    t = J(deg + 1, 1, a) \ ik \ J(deg + 1, 1, b)
    nb = rows(t) - deg - 1
    x = st_data(., v)
    B = J(rows(x), nb, .)
    for (i = 1; i <= rows(x); i++) {
        xi = x[i]
        if (xi >= .) continue
        N = J(rows(t) - 1, 1, 0)
        for (j = 1; j <= rows(t) - 1; j++) {
            if (t[j] <= xi & xi < t[j + 1]) N[j] = 1
        }
        if (xi == b) N[nb] = 1
        for (k = 2; k <= deg + 1; k++) {
            for (j = 1; j <= rows(t) - k; j++) {
                d1 = t[j + k - 1] - t[j]
                d2 = t[j + k] - t[j + 1]
                w1 = (d1 > 0 ? (xi - t[j]) / d1 * N[j] : 0)
                w2 = (d2 > 0 ? (t[j + k] - xi) / d2 * N[j + 1] : 0)
                N[j] = w1 + w2
            }
        }
        B[i, .] = N[1..nb]'
    }
    st_store(., pre :+ strofreal(1..df), B[., 2..nb])
}
end
