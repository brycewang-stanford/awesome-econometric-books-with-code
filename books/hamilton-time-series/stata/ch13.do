* Hamilton, Time Series Analysis, Chapter 13 (RcompHam94 p376.R): the Kalman filter.
clear all
do ham_setup.do
parity_open ch13

hamq coninc
gen double ygr = ln(GYD82) - ln(L.GYD82)
gen double cgr = ln(GC82) - ln(L.GC82)
quietly summarize ygr
replace ygr = ygr - r(mean)
quietly summarize cgr
replace cgr = cgr - r(mean)

* sigma2_c = 1, no measurement error (the maximum of the book's model has r = 0)
constraint define 1 [ygr]e1 = 1
constraint define 2 [cgr]e2 = 1
constraint define 3 [/state]var(fc) = 1
sspace (fc L.fc, state noconstant) (e1 L.e1, state noconstant) (e2 L.e2, state noconstant) ///
       (ygr fc e1, noconstant noerror) (cgr fc e2, noconstant noerror), covstate(diagonal) constraints(1 2 3)
file write pfile "ex13_376_mle,phic," %21.0g (_b[fc:L.fc]) "," %21.0g (_se[fc:L.fc]) _n
file write pfile "ex13_376_mle,phi1," %21.0g (_b[e1:L.e1]) "," %21.0g (_se[e1:L.e1]) _n
file write pfile "ex13_376_mle,phi2," %21.0g (_b[e2:L.e2]) "," %21.0g (_se[e2:L.e2]) _n
file write pfile "ex13_376_mle,g1," %21.0g (_b[ygr:fc]) "," %21.0g (_se[ygr:fc]) _n
file write pfile "ex13_376_mle,g2," %21.0g (_b[cgr:fc]) "," %21.0g (_se[cgr:fc]) _n
file write pfile "ex13_376_mle,var_s1," %21.0g (_b[/state:var(e1)]) "," %21.0g (_se[/state:var(e1)]) _n
file write pfile "ex13_376_mle,var_s2," %21.0g (_b[/state:var(e2)]) "," %21.0g (_se[/state:var(e2)]) _n
file write pfile "ex13_376_mle,_N," %21.0g (e(N)) "," _n
psc ex13_376_ll e(ll)
predict double fcs if !missing(ygr), states smethod(smooth) equation(fc)
preserve
keep if !missing(ygr)
forvalues t = 1/`=_N' {
    file write pfile "ex13_376_smooth,t`t'," %21.0g (fcs[`t']) ",0" _n
}
restore
drop fcs

* the book's ten-parameter model (g and sigma_c free, measurement errors)
constraint drop 3
sspace (fc L.fc, state noconstant) (e1 L.e1, state noconstant) (e2 L.e2, state noconstant) ///
       (ygr fc e1, noconstant) (cgr fc e2, noconstant), covstate(diagonal) covobserved(diagonal) constraints(1 2)
psc ex13_376_ll_book e(ll)

* Kalman filter of y_t = .5 + e_t + .8 e_{t-1}, sigma2 = 2 (p. 382), in Mata
mata:
F = (0, 0 \ 1, 0)
Q = (2, 0 \ 0, 0)
H = (1 \ .8)
A = .5
y = (1, .5, 1.5, 2.5, 3.5)
P = luinv(I(4) - F#F) * vec(Q)
P = rowshape(P, 2)'
xi = (0 \ 0)
L = 0
X = J(5, 2, .)
for (t = 1; t <= 5; t++) {
    V = invsym(H' * P * H)
    K = P * H * V
    w = y[t] - A - H' * xi
    xt = xi + K * w
    Pt = P - K * H' * P
    X[t, .] = xt'
    L = L - .5*ln(2*pi()) + .5*ln(det(V)) - .5 * w' * V * w
    xi = F * xt
    P = F * Pt * F' + Q
}
st_matrix("KX", X)
st_numscalar("KL", L)
end
local k = 0
forvalues t = 1/5 {
    forvalues j = 1/2 {
        local ++k
        file write pfile "ex13_382_filter,x`k'," %21.0g (KX[`t',`j']) ",0" _n
    }
}
psc ex13_382_ll KL

parity_close
