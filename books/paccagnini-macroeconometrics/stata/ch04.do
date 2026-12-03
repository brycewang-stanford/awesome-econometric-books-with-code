* Paccagnini, Macroeconometrics, Chapter 4 -- example1_Cholesky_VAR.py and
* example2_proxy_svar.py. The historical decomposition and the proxy-SVAR
* responses are computed in Mata from the VAR estimates; the proxy impact
* vector is an IV regression of the VAR residuals.
clear all
do pa_setup.do
parity_open ch04
capture erase ch04_irf.irf

mata:
// MA coefficients Phi_0..Phi_H (stacked K x K blocks) of a var fit with K
// variables and p lags: e(b) holds, per equation, L1..Lp of each variable, _cons
real matrix phi(real rowvector b, real scalar K, real scalar p, real scalar H)
{
    real matrix A, Phi
    real scalar i, k, j, h, m
    m = K*p + 1
    A = J(K, K*p, 0)
    for (i = 1; i <= K; i++) {
        for (k = 1; k <= K; k++) {
            for (j = 1; j <= p; j++) A[i, (j-1)*K + k] = b[(i-1)*m + (k-1)*p + j]
        }
    }
    Phi = J(K*(H+1), K, 0)
    Phi[1..K, .] = I(K)
    for (h = 1; h <= H; h++) {
        for (j = 1; j <= min((h, p)); j++) {
            Phi[(h*K+1)..((h+1)*K), .] = Phi[(h*K+1)..((h+1)*K), .] + A[., ((j-1)*K+1)..(j*K)] * Phi[((h-j)*K+1)..((h-j+1)*K), .]
        }
    }
    return(Phi)
}
end

* ---------------------------------------------------------------- Example 1
import delimited using "$pa/qd.csv", clear asdouble
tsset q, quarterly
generate double gdp_growth = 100*(ln(gdpc1) - ln(L.gdpc1))
generate double oil_growth = 100*(ln(oilpricex) - ln(L.oilpricex))
generate double inflation = 100*(ln(gdpctpi) - ln(L.gdpctpi))
keep if inrange(q, tq(1971q1), tq(2007q4))
local V gdp_growth oil_growth inflation fedfunds
var `V', lags(1/4) dfk
local N1 = e(N)
matrix S1 = e(Sigma)
matrix P = cholesky(S1)
matrix b1v = e(b)
local k = 0
forvalues i = 1/4 {
    forvalues j = 1/`i' {
        local ++k
        pnum ex4_1_chol p1c`k' P[`i',`j']
    }
}
local k = 0
foreach e of local V {
    local ++k
    predict double u`k' if e(sample), residuals equation(`e')
}
irf create chol, set(ch04_irf) step(21)
* historical decomposition at residuals 21, 61, 101, 144 (1977q1 ... 2007q4)
mata:
    b = st_matrix("b1v")
    P = st_matrix("P")
    U = st_data(., "u1 u2 u3 u4", 0)
    E = U * luinv(P)'
    T = rows(U)
    Phi = phi(b, 4, 4, T)
    names = tokens("`V'")
    for (i = 1; i <= 4; i++) {
        for (j = 1; j <= 4; j++) {
            for (tt = 1; tt <= 4; tt++) {
                t = (21, 61, 101, 144)[tt]
                c = 0
                for (s = 1; s <= t; s++) c = c + (Phi[((t-s)*4+1)..((t-s+1)*4), .] * P[., j])[i] * E[s, j]
                st_numscalar("hd", c)
                stata(sprintf(`"pnum ex4_3_hd_%s s%g_t%g hd"', names[i], j, t + 3))
            }
        }
    }
end

* ---------------------------------------------------------------- Example 2
import delimited using "$pa/rr.csv", clear asdouble
keep q resid_romer
tempfile rr
save `rr'
import delimited using "$pa/fred3.csv", clear asdouble
merge 1:1 q using `rr', keep(match master) nogenerate
tsset q, quarterly
generate double gdp_growth = 400*(ln(gdpc1) - ln(L.gdpc1))
generate double inflation = 400*(ln(gdpdef) - ln(L.gdpdef))
generate double rr_shock = resid_romer
keep if inrange(q, tq(1970q1), tq(2007q4)) & !missing(gdp_growth, inflation, fedfunds, rr_shock)
local V2 gdp_growth inflation fedfunds
var `V2', lags(1/4) dfk
local N2 = e(N)
matrix b2 = e(b)
local k = 0
foreach e of local V2 {
    local ++k
    predict double v`k' if e(sample), residuals equation(`e')
}
irf create chol2, set(ch04_irf) step(40)
regress v3 rr_shock
pnum ex4_4_first_stage F e(F) r2 e(r2) n e(N)
ivregress 2sls v1 (v3 = rr_shock)
scalar b1 = _b[v3]
ivregress 2sls v2 (v3 = rr_shock)
scalar b2_ = _b[v3]
pnum ex4_5_proxy_b gdp_growth b1 inflation b2_ fedfunds 1
mata:
    Phi = phi(st_matrix("b2"), 3, 4, 40)
    bb = (st_numscalar("b1") \ st_numscalar("b2_") \ 1)
    names = tokens("`V2'")
    for (h = 0; h <= 40; h++) {
        r = Phi[(h*3+1)..((h+1)*3), .] * bb
        for (i = 1; i <= 3; i++) {
            st_numscalar("x", r[i])
            stata(sprintf("pnum ex4_6_proxy_irf_%s h%g x", names[i], h))
        }
    }
end

* ---------------------------------------------------------------- irf file
use ch04_irf.irf, clear
sort irfname impulse response step
forvalues i = 1/`=_N' {
    local s = step[`i']
    local imp = impulse[`i']
    local res = response[`i']
    if irfname[`i'] == "chol" {
        if "`imp'" == "fedfunds" & `s' <= 20 {
            file write pfile "ex4_1_irf_mp_`res',h`s'," %21.0g (oirf[`i']) "," %21.0g (stdoirf[`i']) _n
        }
        if inlist(`s', 1, 4, 8, 12, 21) pnum ex4_2_fevd `imp'_`res'_`s' fevd[`i']
    }
    else if "`imp'" == "fedfunds" pnum ex4_6_chol_irf_`res' h`s' oirf[`i']
}
foreach e in gdp_growth oil_growth inflation fedfunds {
    file write pfile "ex4_1_irf_mp_`e',_N,`N1'," _n
}
erase ch04_irf.irf
parity_close
