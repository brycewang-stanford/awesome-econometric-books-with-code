* Pfaff, Chapter 3 (listings 3-2 and 3-4): autocorrelations of a long- and a
* short-memory series and the GPH regression, on NumPy draws written by
* ch03_nonstationary.py. Listing 3-1 and 3-2's figures are not reproduced;
* the R/S statistic of listing 3-3 is not a StatsPAI computation.
clear all
do pf_setup.do
parity_open ch03

* 3.2 autocorrelations
import delimited using "$sim/ch03_longmem.csv", clear asdouble
generate t = _n
tsset t
foreach x in y1 y2 {
    corrgram `x', lags(100)
    matrix A = r(AC)
    matrix P = r(PAC)
    matrix Q = r(Q)
    foreach k in 1 2 5 10 20 50 100 {
        pnum ex3_2_acf_`x' ac`k' A[1,`k'] pac`k' P[1,`k'] Q`k' Q[1,`k']
    }
}

* 3.4 the periodogram as R's spec.pgram computes it: remove a least-squares
* line, taper 10% of each end with a split cosine bell, |DFT|^2 / (n u2)
* at the Fourier frequencies j/n, j = 1..n/2 (Stata's pergram neither
* detrends nor tapers)
import delimited using "$sim/ch03_d03.csv", clear asdouble
mata:
y = st_data(., "y")
n = rows(y)
t = (1::n) :- (n + 1)/2
y = y :- mean(y)
y = y - t * (sum(y :* t) / sum(t :^ 2))
m = floor(n * 0.1)
w = 0.5 * (1 :- cos(pi() * (2*(1::m) :- 1) / (2*m)))
y = y :* (w \ J(n - 2*m, 1, 1) \ w[m::1])
u2 = 1 - (5/8) * 0.1 * 2
j = (1::floor(n/2))'
arg = (1::n) * j * (2 * pi() / n)
re = colsum(y :* cos(arg))
im = colsum(y :* sin(arg))
spec = ((re :^ 2 + im :^ 2) / n / u2)'
freq = j' / n
st_matrix("SPEC", (freq, spec))
end
clear
svmat double SPEC, names(c)
rename (c1 c2) (freq spec)
foreach j in 1 2 10 100 250 500 {
    pnum ex3_4_spec j`j' spec[`j']
}
generate double lhs = ln(spec)
generate double rhs = ln(4*sin(freq/2)^2)
regress lhs rhs
pex ex3_4_gph
matrix V = e(V)
local xtx22 = V[1,1] / e(rmse)^2
pnum ex3_4_gph_se se_book sqrt(`xtx22'*_pi/6) d -_b[rhs]
parity_close
