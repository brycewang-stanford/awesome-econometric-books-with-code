* Ding, Chapter 9 -- Stata reference run (reads the draws of ch09_regression_adjustment_superpopulation.py).
clear all
do dn_setup.do
parity_open ch09
mata:
R = 2000; n = 500
XX = dn_draws("ch09", R*n, 2)
U1 = dn_draws("ch09", R, n, R*n*2)
U0 = dn_draws("ch09", R, n, R*n*3)
Z  = dn_draws("ch09", R, n, R*n*4)
res = J(R, 3, .)
b = .; V = .
for (r = 1; r <= R; r++) {
    X = XX[((r-1)*n+1)..(r*n), .]
    z = Z[r, .]'
    y = z :* (X[., 1] + X[., 1]:^2 + U1[r, .]') + (1 :- z) :* (X[., 2] + X[., 2]:^2 + U0[r, .]')
    if (r == 1) {
        st_addobs(n)
        st_store(., st_addvar("double", ("y", "z", "x1", "x2")), (y, z, X))
    }
    xs = dn_scale(X)
    dn_ols(y, (J(n, 1, 1), z, xs, z :* xs), "hc3", b, V)
    inter = b[5..6]
    res[r, .] = (b[2], sqrt(V[2, 2]), sqrt(V[2, 2] + inter' * variance(xs) * inter / n))
}
est = res[., 1]
st_matrix("S", (mean(est), sqrt(variance(est)), mean(res[., 2]), mean(abs(est) :<= 1.96 * res[., 2]),
                mean(res[., 3]), mean(abs(est) :<= 1.96 * res[., 3])))
end
* the first sample with regress
foreach v in x1 x2 {
    summarize `v'
    generate double s_`v' = (`v' - r(mean)) / r(sd)
}
regress y z s_x1 s_x2 c.z#c.s_x1 c.z#c.s_x2, vce(hc3)
matrix b = e(b)
matrix C = (b[1,4], b[1,5])
corr s_x1 s_x2, covariance
matrix Sx = r(C)
matrix Q = C * Sx * C'
pnum sec9_2_first est _b[z] se_ehw _se[z] se_super sqrt(_se[z]^2+Q[1,1]/500)
pnum sec9_2_sim bias S[1,1] sd S[1,2] se_ehw S[1,3] cover_ehw S[1,4] se_super S[1,5] cover_super S[1,6]
parity_close
