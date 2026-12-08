* Common set-up of the reference runs: the parity helpers, the data cache
* (python bem_data.py writes the CSV copies there) and the closed-form
* Normal-Gamma posterior used by Chapters 11, 16 and 17.
version 18
set more off
adopath + "../../../tools/stata"
adopath + "`c(pwd)'"
local cache : env BEM_CACHE
if "`cache'" == "" local cache "`: env HOME'/.cache/bem-data"
global csv "`cache'/csv"

capture program drop ckload
program define ckload
    * ckload <table>: one analysis table of bem_data.py, in double precision
    args t
    import delimited using "$csv/`t'.csv", clear asdouble case(preserve)
end

capture mata: mata drop conjpost()
mata:
// Natural conjugate Normal-Gamma posterior (Koop's notation, ch11q3.m):
// beta | h ~ N(b0, V0 / h), h ~ Gamma(s02^-1, v0). Writes one parity row per
// coefficient (posterior mean, posterior sd) and sigma2 (mean, sd of the
// inverse gamma) to the Stata matrix CJ and the log marginal likelihood to
// the scalar CJ_lml; pmat writes them to the parity file.
void conjpost(real colvector y, real matrix X, real colvector b0,
              real matrix V0, real scalar v0, real scalar s02)
{
    real scalar n, k, v, s2, v1, v1s12, lml
    real matrix XX, V1, V0i, bcov
    real colvector bols, b1
    n = rows(y); k = cols(X)
    XX = cross(X, X); bols = invsym(XX) * cross(X, y)
    v = n - k; s2 = (y - X * bols)' (y - X * bols) / v
    V0i = invsym(V0); V1 = invsym(V0i + XX)
    b1 = V1 * (V0i * b0 + XX * bols)
    v1 = v0 + n
    v1s12 = v0 * s02 + v * s2 + (bols - b0)' invsym(V0 + invsym(XX)) * (bols - b0)
    bcov = V1 * v1s12 / (v1 - 2)
    st_matrix("CJ", (b1, sqrt(diagonal(bcov))) \ (v1s12 / (v1 - 2), sqrt(2 / (v1 - 4)) * v1s12 / (v1 - 2)))
    lml = lngamma(.5 * v1) + .5 * v0 * ln(v0 * s02) - lngamma(.5 * v0) - .5 * n * ln(pi()) +
          .5 * ln(det(V1) / det(V0)) - .5 * v1 * ln(v1s12)
    st_numscalar("CJ_lml", lml)
    st_numscalar("CJ_N", n)
}
end

capture program drop pmat
program define pmat
    * pmat <id> <matrix> <names> [, n(#)]: one parity row per row of the
    * matrix (column 1 = estimate, column 2 = standard error or posterior sd)
    syntax anything [, n(real -1)]
    gettoken id anything : anything
    gettoken M names : anything
    local k = rowsof(`M')
    forvalues j = 1/`k' {
        local nm : word `j' of `names'
        file write pfile "`id',`nm'," %21.0g (`M'[`j', 1]) "," %21.0g (`M'[`j', 2]) _n
    }
    if `n' >= 0 file write pfile "`id',_N," %21.0g (`n') "," _n
end

capture program drop pconj
program define pconj
    * pconj <id> <y> <xvars incl. a constant column> , b0(matrix) v0(matrix) nu0(#) s02(#) names(...)
    syntax anything, b0(name) vv0(name) nu0(real) s02(real) names(string)
    gettoken id anything : anything
    gettoken y xs : anything
    mata: conjpost(st_data(., "`y'"), st_data(., "`xs'"), st_matrix("`b0'"), st_matrix("`vv0'"), `nu0', `s02')
    pmat `id' CJ `names' sigma2, n(`=CJ_N')
    psc `id'_lml CJ_lml
end
