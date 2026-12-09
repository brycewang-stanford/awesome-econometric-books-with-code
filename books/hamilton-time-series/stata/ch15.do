* Hamilton, Time Series Analysis, Chapter 15 (RcompHam94 p448.R): the GPH
* log-periodogram estimate of d (fracdiff::fdGPH). Stata has no GPH command:
* the periodogram of the demeaned series is computed in Mata and the
* regression is run with regress.
clear all
do ham_setup.do
parity_open ch15

capture program drop pgph
program define pgph
    * pgph <var>, id(): regress log I(l_j) on log(4 sin^2(l_j/2)), l_j = 2 pi j/T,
    * j = 1..floor(T^0.5); d = -slope
    syntax varname, id(string)
    preserve
    mata: _pgph("`varlist'")
    clear
    svmat double G, names(c)
    rename (c1 c2) (lI lx)
    regress lI lx
    local m = e(N)
    matrix V = e(V)
    local xtx = V[1,1] / e(rmse)^2
    pnum `id' d -_b[lx] se_reg _se[lx] se_as sqrt(`xtx'*_pi^2/6) m `m'
    restore
end
mata:
void _pgph(string scalar v)
{
    real colvector x, j, lam, I
    real matrix arg
    real scalar n, m
    x = st_data(., v)
    n = rows(x)
    x = x :- mean(x)
    m = floor(n^0.5)
    j = (1::m)
    lam = 2 * pi() * j / n
    arg = (1::n) * lam'
    I = ((colsum(x :* cos(arg)) :^ 2 + colsum(x :* sin(arg)) :^ 2) / n)'
    st_matrix("G", (log(I), log(4 * sin(lam / 2) :^ 2)))
}
end

hamq gnptbill
gen double lgnp = ln(GNP)
pgph lgnp, id(ex15_448_gnp)
pgph TBILL, id(ex15_448_tbill)

parity_close
