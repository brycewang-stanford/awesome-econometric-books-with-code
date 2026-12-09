* Hamilton, Time Series Analysis, Chapter 6 (RcompHam94 p167.R): the sample
* spectrum of industrial production and R's smoothed spectrum() estimates.
clear all
do ham_setup.do
do ham_mvspec.do
parity_open ch06

capture program drop pbartlett
program define pbartlett
    * pbartlett <var>, id() q(): Hamilton [6.3.15], the Bartlett lag-window estimate
    * (1/2pi)[g0 + 2 sum_{j<=q} (1 - j/(q+1)) gj cos(w j)] from the demeaned sample
    * autocovariances (divisor T), at w = pi k/499, k = 0..499 (StatsPAI's grid)
    syntax varname, id(string) q(integer)
    mata: _pbartlett("`varlist'", `q')
    forvalues k = 1/500 {
        file write pfile "`id',s`k'," %21.0g (S[1,`k']) ",0" _n
    }
end
mata:
void _pbartlett(string scalar v, real scalar q)
{
    real colvector x, g, w, om
    real rowvector s
    real scalar n, j, k
    x = st_data(., v)
    n = rows(x)
    x = x :- mean(x)
    g = J(q + 1, 1, .)
    for (j = 0; j <= q; j++) g[j + 1] = (x[|1 \ n - j|]' * x[|j + 1 \ n|]) / n
    w = 1 :- (1::q) :/ (q + 1)
    s = J(1, 500, .)
    for (k = 0; k < 500; k++) {
        s[k + 1] = (g[1] + 2 * sum(w :* g[|2 \ q + 1|] :* cos((1::q) * pi() * k / 499))) / (2 * pi())
    }
    st_matrix("S", s)
}
end

import delimited using "$csv/indprod.csv", clear asdouble case(preserve)
gen m = ym(year, month)
format m %tm
tsset m
keep if inrange(m, tm(1947m1), tm(1989m11))
gen double lx = ln(IPMFG6)
gen double g1 = 100 * (lx - L.lx)
gen double g12 = 100 * (lx - L12.lx)

* [6.2.5] from all T-1 sample autocovariances = the demeaned periodogram / 2 pi
pspec IPMFG6, id(ex6_167_raw) taper(0) demean nofast scale(`=1/(2*c(pi))')

* spectrum(x, span=s): spec.pgram with a modified Daniell kernel, taper 0.1,
* linear detrending and fast padding (R's defaults)
pspec IPMFG6, id(ex6_167_daniell_level) spans(10) taper(0.1)
preserve
keep if !missing(g1)
pspec g1, id(ex6_167_daniell_growth) spans(6) taper(0.1)
* [6.3.15], Bartlett window, q = 12 (Figures 6.5 and 6.6)
pbartlett g1, id(ex6_167_bartlett_growth) q(12)
restore
preserve
keep if !missing(g12)
pbartlett g12, id(ex6_167_bartlett_year) q(12)
restore
keep if !missing(g12)
pspec g12, id(ex6_167_daniell_year) spans(20) taper(0.1)

parity_close
