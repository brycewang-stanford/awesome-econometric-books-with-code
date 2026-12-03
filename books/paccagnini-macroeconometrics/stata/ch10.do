* Paccagnini, Macroeconometrics, Chapter 10 -- the linear VAR(2) and the
* threshold VAR (Approach 3) of
* Chapter10_empirical_examples_nonlinearities_corrected.py; the threshold
* grid search in Mata.
clear all
do pa_setup.do
parity_open ch10

import delimited using "$pa/fred3.csv", clear asdouble
drop if missing(fedfunds)
tsset q, quarterly
generate double gdp_growth = 400*(ln(gdpc1) - ln(L.gdpc1))
generate double inflation = 400*(ln(gdpdef) - ln(L.gdpdef))
keep if inrange(q, tq(1960q1), tq(2019q4))
local V gdp_growth inflation fedfunds
var `V', lags(1/2)
foreach e of local V {
    pex ex10_1_var_`e', eq(`e')
}

mata:
real scalar pctl(real colvector x, real scalar q)
{
    real colvector s
    real scalar h, lo
    s = sort(x, 1)
    h = (rows(s) - 1) * q
    lo = floor(h)
    if (lo + 1 >= rows(s)) return(s[rows(s)])
    return(s[lo+1] + (h - lo) * (s[lo+2] - s[lo+1]))
}
real scalar ssr(real matrix X, real matrix Y, real colvector m, real matrix B, real matrix R)
{
    real matrix Xs, Ys
    Xs = select(X, m); Ys = select(Y, m)
    B = qrsolve(Xs, Ys)
    R = Ys - Xs*B
    return(sum(R:^2))
}
Y = st_data(., "gdp_growth inflation fedfunds")
Tr = rows(Y); N = 3; L = 2
Yt = Y[(L+1)..Tr, .]
Xt = Y[L..(Tr-1), .], Y[(L-1)..(Tr-2), .], J(Tr-L, 1, 1)
T = rows(Yt)
ys = Y[L..(Tr-1), 1]
g = rangen(pctl(ys, .15), pctl(ys, .85), 100)
sse = J(100, 1, .)
B = .; R = .
for (i = 1; i <= 100; i++) {
    m = ys :<= g[i]
    if (sum(m) >= 15 & sum(1 :- m) >= 15) sse[i] = ssr(Xt, Yt, m, B, R) + ssr(Xt, Yt, 1 :- m, B, R)
}
ii = .; ww = .; B1 = .; R1 = .; B2 = .; R2 = .; Bl = .; Rl = .
minindex(sse, 1, ii, ww)
tau = g[ii[1]]
m = ys :<= tau
s1 = ssr(Xt, Yt, m, B1, R1); s2 = ssr(Xt, Yt, 1 :- m, B2, R2)
sl = ssr(Xt, Yt, J(T, 1, 1), Bl, Rl)
k = N*(N*L + 1)
Sl = Rl'Rl/T; St = (R1 \ R2)'(R1 \ R2)/T
lll = -T*N/2*ln(2*pi()) - T/2*ln(det(Sl)) - T/2
llt = -T*N/2*ln(2*pi()) - T/2*ln(det(St)) - T/2
vals = (tau, sum(m), g[1], g[100], sse[ii[1]], sl, (sl - sse[ii[1]])/sse[ii[1]]*T, -2*lll + 2*k, -2*lll + ln(T)*k, -2*llt + 4*k, -2*llt + ln(T)*2*k)
nms = ("tau", "n_low", "grid_lo", "grid_hi", "sse", "sse_lin", "sup_lm", "aic_lin", "bic_lin", "aic_tvar", "bic_tvar")
for (j = 1; j <= 11; j++) {
    st_numscalar("x", vals[j]); stata("pnum ex10_2_tvar " + nms[j] + " x")
}
vn = ("gdp_growth", "inflation", "fedfunds")
for (i = 1; i <= 3; i++) {
    for (j = 1; j <= rows(B1); j++) {
        st_numscalar("x", B1[j, i]); stata(sprintf("pnum ex10_3_low %s_%g x", vn[i], j - 1))
    }
}
for (i = 1; i <= 3; i++) {
    for (j = 1; j <= rows(B2); j++) {
        st_numscalar("x", B2[j, i]); stata(sprintf("pnum ex10_3_high %s_%g x", vn[i], j - 1))
    }
}
end
parity_close
