* Imbens and Rubin, chapter 10 -- Stata reference run for ch10_paired.py
clear all
do ir_setup.do
parity_open ch10

import delimited using "$ird/CTW_Imbens_Rubin_Chap10.csv", clear asdouble
rename g G
rename w W
rename x X
rename y Y
sort G W

* paired estimator: mean and s.e. of the pair differences
preserve
keep G W Y
reshape wide Y, i(G) j(W)
generate double d = Y1 - Y0
quietly summarize d
pest ex10_1_pair r(mean) r(sd)/sqrt(r(N))
restore

* exact Fisher p-values over the 256 within-pair assignments
mata:
y = st_data(., "Y"); w = st_data(., "W"); x = st_data(., "X"); g = st_data(., "G")
J = 8
D = J(16, J, 0)
for (j = 1; j <= J; j++) D[., j] = (g :== j)
function dm(real colvector y, real colvector w) return(mean(select(y, w)) - mean(select(y, 1 :- w)))
function bols(real colvector y, real colvector w, real colvector x, real matrix D) {
    real matrix Z
    Z = (w, x, D)
    return((invsym(cross(Z, Z)) * cross(Z, y))[1])
}
o1 = dm(y, w); o2 = bols(y, w, x, D)
c1 = 0; c2 = 0
for (k = 0; k < 256; k++) {
    wk = J(16, 1, 0)
    for (j = 1; j <= J; j++) {
        bit = mod(floor(k / 2^(j - 1)), 2)
        rows = selectindex(g :== j)
        wk[rows[1]] = bit; wk[rows[2]] = 1 - bit
    }
    c1 = c1 + (abs(dm(y, wk)) >= abs(o1) - 1e-10 * max((1, abs(o1))))
    c2 = c2 + (abs(bols(y, wk, x, D)) >= abs(o2) - 1e-10 * max((1, abs(o2))))
}
st_numscalar("p1", c1 / 256); st_numscalar("p2", c2 / 256); st_numscalar("o2", o2)

// Fisher interval: exact p-value of the sharp null Y(1) - Y(0) = t on a grid
// of step 0.1 from -10 to 40 (the average pair difference of Y - t*W)
W = J(16, 256, 0)
for (k = 0; k < 256; k++) {
    for (j = 1; j <= J; j++) {
        bit = mod(floor(k / 2^(j - 1)), 2)
        rows = selectindex(g :== j)
        W[rows[1], k + 1] = bit; W[rows[2], k + 1] = 1 - bit
    }
}
lo = .; hi = .; pv = J(3, 1, .)
for (i = 0; i <= 500; i++) {
    t = round(-10 + 0.1 * i, 1e-10)
    y0 = y - t * w
    o = dm(y0, w)
    c = 0
    for (k = 1; k <= 256; k++) c = c + (abs(dm(y0, W[., k])) >= abs(o) - 1e-10 * max((1, abs(o))))
    p = c / 256
    if (p > 0.05) {
        if (lo == .) lo = t
        hi = t
    }
    if (i == 150) pv[1] = p
    if (i == 200) pv[2] = p
    if (i == 250) pv[3] = p
}
st_numscalar("lo", lo); st_numscalar("hi", hi)
st_numscalar("p5", pv[1]); st_numscalar("p10", pv[2]); st_numscalar("p15", pv[3])
end
psc ex10_2_fep p1
psc ex10_3_stat o2
psc ex10_3_fep_x p2
pnum ex10_5_fisher_ci lower lo upper hi p_5 p5 p_10 p10 p_15 p15

regress Y i.G W X
pex ex10_4_reg

parity_close
