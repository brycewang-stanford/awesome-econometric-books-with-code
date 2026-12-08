* Chan, Koop, Poirier and Tobias, Bayesian Econometric Methods (2nd ed.), Chapter 17 (ch17.do).
clear all
do ck_setup.do
parity_open ch17

* 17.1 AR(3) in log real GDP: posterior mean = OLS
ckload realgdp
tsset t
regress ly L(1/3).ly
pex ex17_1
* posterior probabilities of explosive / oscillatory roots, 200,000 t draws
matrix b = e(b)
matrix V = e(V)
local v = e(df_r)
mata:
    rseed(1717)
    b = st_matrix("b"); V = st_matrix("V"); v = strtoreal(st_local("v"))
    // e(b) is (L1 L2 L3 _cons); e(V) = s2 (X'X)^-1 is the scale of the t posterior
    C = cholesky(V); R = 200000; nexp = 0; nosc = 0
    for (r = 1; r <= R; r++) {
        d = b' + C * rnormal(4, 1, 0, 1) / sqrt(rchi2(1, 1, v) / v)
        A = (d[1], d[2], d[3] \ 1, 0, 0 \ 0, 1, 0)
        lam = eigenvalues(A)
        if (max(abs(lam)) > 1) nexp++
        if (sum(abs(Im(lam)) :> 0) == 2) nosc++
    }
    st_numscalar("pexp", nexp / R); st_numscalar("posc", nosc / R)
end
psc ex17_1_explosive pexp
psc ex17_1_oscillatory posc

* 17.2 TAR(2), threshold at the mean of y(t-1), natural conjugate prior
ckload realgdp
drop if missing(dy)
replace t = _n
tsset t
gen double dy1 = L.dy
gen double dy2 = L2.dy
* least-squares TAR with the threshold estimated (default 10% trimming), on the same 231 observations
threshold dy if !missing(L2.dy), threshvar(L.dy) regionvars(L.dy L2.dy)
matrix list e(thresholds)
matrix th = e(thresholds)
psc ex17_2_ls_threshold th[1, 2]
matrix R1 = (_b[Region1:L.dy], _se[Region1:L.dy] \ _b[Region1:L2.dy], _se[Region1:L2.dy] \ _b[Region1:_cons], _se[Region1:_cons])
pmat ex17_2_ls R1 dy1 dy2 _cons, n(`=e(N)')
drop if missing(dy2)
summarize dy1, meanonly
gen double r1 = dy1 <= r(mean)
gen double r1_y1 = r1 * dy1
gen double r1_y2 = r1 * dy2
gen double r2 = 1 - r1
gen double r2_y1 = r2 * dy1
gen double r2_y2 = r2 * dy2
matrix b0 = J(6, 1, 0)
matrix V0 = I(6)
pconj ex17_2 dy r1 r1_y1 r1_y2 r2 r2_y1 r2_y2, b0(b0) vv0(V0) nu0(5) s02(1) names(r1 r1_y1 r1_y2 r2 r2_y1 r2_y2)

parity_close
