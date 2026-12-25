* Sheppard, Chapter 31 (ch31.do): GJR-GARCH of FTSE returns, Fama-MacBeth
* regressions with their GMM covariance, and two-step GMM risk premia.
clear all
do pye_setup.do
parity_open ch31

* ---- 31.1 GJR-GARCH(1,1) of 100 x FTSE 100 returns, robust covariance ----
pye_use ftse
generate t = _n
tsset t
generate double r = 100 * (AdjClose / L.AdjClose - 1)
* tsfine.ado: finished with difference steps small enough for a flat or kinked likelihood
tsfine arch r, arch(1) tarch(1) garch(1) vce(robust) technique(nr) nrtolerance(1e-7) tolerance(1e-12) ltolerance(1e-14) iterate(200)
local ll = e(ll)
local N = e(N)
* the notes' parametrisation: gamma on negative shocks, alpha = arch + tarch
nlcom (mu: _b[r:_cons]) (omega: _b[ARCH:_cons]) (alpha1: _b[ARCH:L.arch] + _b[ARCH:L.tarch]) ///
      (gamma1: -_b[ARCH:L.tarch]) (beta1: _b[ARCH:L.garch]), post
local args
foreach p in mu omega alpha1 gamma1 beta1 {
    local args `args' `p' _b[`p'] _se[`p']
}
pbse sec31_1_gjr `args'
file write pfile "sec31_1_gjr,_N," %21.0g (`N') "," _n
pnum sec31_1_gjr_ll ll `ll'

* ---- 31.2 Fama-MacBeth ----
pye_use famafrench
global ports S1V1 S1V2 S1V3 S1V4 S1V5 S2V1 S2V2 S2V3 S2V4 S2V5 S3V1 S3V2 S3V3 S3V4 S3V5 S4V1 S4V2 S4V3 S4V4 S4V5 S5V1 S5V2 S5V3 S5V4 S5V5
foreach p of global ports {
    replace `p' = `p' - RF
}
frame create cs str6 port double(avg VWMe SMB HML)
foreach p of global ports {
    regress `p' VWMe SMB HML
    pex sec31_2_ts_`p'
    local bv = _b[VWMe]
    local bs = _b[SMB]
    local bh = _b[HML]
    quietly summarize `p'
    frame post cs ("`p'") (r(mean)) (`bv') (`bs') (`bh')
}
frame cs: regress avg VWMe SMB HML, noconstant
frame cs: pex sec31_2_cs

* the just-identified GMM problem of the two passes (103 moments)
capture program drop fm_eval
program define fm_eval
    version 18
    syntax varlist if, at(name)
    tempvar touse
    quietly generate byte `touse' = 0
    quietly replace `touse' = 1 `if'
    mata: fm_moments("`varlist'", "`at'", "`touse'", "$ports", 1)
end

capture mata: mata drop fm_moments()
mata:
// cons = 1: moments (e_i, e_i f') per portfolio and sum_i (r_i - b_i'lam) b_i
//            (parameters a_i, b_i per portfolio, then lam)
// cons = 0: moments e_i f' per portfolio and r_i - b_i'lam (parameters b_i, then lam)
void fm_moments(string scalar mv, string scalar at, string scalar touse,
                string scalar ports, real scalar cons)
{
    real matrix M, R, F, X, P, B, e, m1
    real rowvector th, lam
    real scalar T, N, K, p, i
    st_view(M, ., tokens(mv), touse)
    R = st_data(., tokens(ports), touse)
    F = st_data(., ("VWMe", "SMB", "HML"), touse)
    th = st_matrix(at)
    T = rows(R); N = cols(R); K = cols(F)
    X = cons ? (J(T, 1, 1), F) : F
    p = cols(X)
    P = rowshape(th[1..N*p], N)'
    lam = th[N*p+1..N*p+K]
    B = P[(cons+1)..p, .]
    e = R - X * P
    m1 = J(T, N*p, .)
    for (i = 1; i <= N; i++) m1[., (i-1)*p+1..i*p] = e[., i] :* X
    if (cons) M[., .] = (m1, (R :- lam * B) * B')
    else       M[., .] = (m1, R :- lam * B)
}
end

* starting values: the two-pass estimates
local pnames
local i = 0
matrix init = J(1, 103, .)
foreach p of global ports {
    local ++i
    quietly regress `p' VWMe SMB HML
    matrix init[1, 4*`i'-3] = (_b[_cons], _b[VWMe], _b[SMB], _b[HML])
    local pnames `pnames' a`i' b`i'_1 b`i'_2 b`i'_3
}
* the risk premia: refit the cross-section regression (the loop has overwritten e())
frame cs: quietly regress avg VWMe SMB HML, noconstant
matrix init[1, 101] = (_b[VWMe], _b[SMB], _b[HML])
local pnames `pnames' lam1 lam2 lam3
matrix colnames init = `pnames'
gmm fm_eval, nequations(103) parameters(`pnames') winitial(identity) onestep from(init) vce(robust) conv_maxiter(200)
local args
foreach nm of local pnames {
    local args `args' `nm' _b[`nm':_cons] _se[`nm':_cons]
}
pbse sec31_2_gmm `args'
* the J test of the 25 alphas: Wald test on the GMM covariance
local hyp
forvalues i = 1/25 {
    local hyp `hyp' [a`i']_cons
}
test `hyp'
pnum sec31_2_gmm_j J r(chi2) df r(df) p r(p)

* ---- 31.3 two-step GMM, every second portfolio ----
global ports13 S1V1 S1V3 S1V5 S2V2 S2V4 S3V1 S3V3 S3V5 S4V2 S4V4 S5V1 S5V3 S5V5
capture program drop gm_eval
program define gm_eval
    version 18
    syntax varlist if, at(name)
    tempvar touse
    quietly generate byte `touse' = 0
    quietly replace `touse' = 1 `if'
    mata: fm_moments("`varlist'", "`at'", "`touse'", "$ports13", 0)
end

frame create cs13 double(avg VWMe SMB HML)
local pnames
local i = 0
matrix init = J(1, 42, .)
foreach p of global ports13 {
    local ++i
    quietly regress `p' VWMe SMB HML
    matrix init[1, 3*`i'-2] = (_b[VWMe], _b[SMB], _b[HML])
    local bv = _b[VWMe]
    local bs = _b[SMB]
    local bh = _b[HML]
    quietly summarize `p'
    frame post cs13 (r(mean)) (`bv') (`bs') (`bh')
    local pnames `pnames' b`i'_1 b`i'_2 b`i'_3
}
frame cs13: quietly regress avg VWMe SMB HML, noconstant
frame cs13: matrix init[1, 40] = (_b[VWMe], _b[SMB], _b[HML])
local pnames `pnames' lam1 lam2 lam3
matrix colnames init = `pnames'
* tight tolerances: with the defaults Gauss-Newton stops after 43 steps of the second step, Q 5e-7
* above the minimum (Q = .04323186 against .04323138); it needs about 140
gmm gm_eval, nequations(52) parameters(`pnames') winitial(identity) twostep center from(init) vce(robust) conv_maxiter(2000) conv_ptol(1e-10) conv_vtol(1e-14)
local args
foreach nm of local pnames {
    local args `args' `nm' _b[`nm':_cons] _se[`nm':_cons]
}
pbse sec31_3_gmm `args'
estat overid
pnum sec31_3_gmm_j J r(J) p r(J_p)

parity_close
