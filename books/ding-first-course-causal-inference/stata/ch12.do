* Ding, Chapter 12 -- Stata reference run. The simulation reads the draws of
* ch12_doubly_robust.py (ch12_<design>.bin) and reproduces the bias and the
* true standard error; the NHANES bootstrap uses the shared resamples
* (ch12_boot.bin). Point estimates on NHANES: teffects ra / ipw / aipw.
clear all
do dn_setup.do
parity_open ch12

mata:
// reg, HT, Hajek, DR (X1 holds the constant)
real rowvector os_est(real colvector z, real colvector y, real matrix X1,
                      real scalar lo, real scalar hi)
{
    real colvector e, m1, m0
    real scalar reg, yt, yc, n
    n = rows(z)
    e = rowmax((J(n, 1, lo), rowmin((J(n, 1, hi), dn_logit(z, X1)))))
    m1 = dn_olsfit(y, X1, z); m0 = dn_olsfit(y, X1, 1 :- z)
    reg = mean(m1 - m0)
    yt = mean(z :* y :/ e); yc = mean((1 :- z) :* y :/ (1 :- e))
    return((reg, yt - yc, yt / mean(z :/ e) - yc / mean((1 :- z) :/ (1 :- e)),
            reg + mean(z :* (y - m1) :/ e) - mean((1 :- z) :* (y - m0) :/ (1 :- e))))
}
real rowvector os_boot(real colvector z, real colvector y, real matrix X1, real matrix I,
                       real scalar lo, real scalar hi)
{
    real matrix R
    real colvector i
    real scalar b
    R = J(rows(I), 4, .)
    for (b = 1; b <= rows(I); b++) {
        i = I[b, .]'
        R[b, .] = os_est(z[i], y[i], X1[i, .], lo, hi)
    }
    return(sqrt(diagonal(variance(R)))')
}
// one simulation design: bias and sd of the four estimators over 500 samples
real matrix os_sim(string scalar lab, real colvector bz, real colvector b1, real colvector b0,
                   real scalar truth)
{
    real matrix X, U, E1, E0, R, xr
    real colvector z, y
    real scalar r, n, S
    S = 500; n = 500
    X = dn_draws("ch12_" + lab, S * n, 2)
    U = dn_draws("ch12_" + lab, S, n, 2 * S * n)
    E1 = dn_draws("ch12_" + lab, S, n, 3 * S * n)
    E0 = dn_draws("ch12_" + lab, S, n, 4 * S * n)
    R = J(S, 4, .)
    for (r = 1; r <= S; r++) {
        xr = J(n, 1, 1), X[((r - 1) * n + 1)::(r * n), .]
        xr = xr, exp(xr[., 2..3])
        z = U[r, .]' :< invlogit(xr * bz)
        y = z :* (xr * b1 + E1[r, .]') + (1 :- z) :* (xr * b0 + E0[r, .]')
        R[r, .] = os_est(z, y, xr[., 1..3], 0, 1)
    }
    R = R :- truth
    return((mean(R) \ sqrt(diagonal(variance(R)))'))
}
end

* 12.3.2 simulation
mata: B = os_sim("11", (0, 1, 1, 0, 0)', (1, 2, 1, 0, 0)', (1, 2, 1, 0, 0)', 0); st_matrix("B11", B)
mata: B = os_sim("01", (-1, 0, 0, 1, -1)', (1, 2, 1, 0, 0)', (1, 1, 1, 0, 0)', 0); st_matrix("B01", B)
mata: B = os_sim("10", (0, 1, 1, 0, 0)', (1, 0, 0, .2, -.1)', (1, 0, 0, -.2, .1)', .2 * exp(.5)); st_matrix("B10", B)
mata: B = os_sim("00", (-1, 0, 0, 1, -1)', (1, 0, 0, .2, -.1)', (1, 0, 0, -.2, .1)', .2 * exp(.5)); st_matrix("B00", B)
foreach d in 11 01 10 00 {
    matrix list B`d'
    pnum sec12_3_sim`d' bias_reg B`d'[1,1] bias_HT B`d'[1,2] bias_Hajek B`d'[1,3] bias_DR B`d'[1,4] sd_reg B`d'[2,1] sd_HT B`d'[2,2] sd_Hajek B`d'[2,3] sd_DR B`d'[2,4]
}

* 12.3.3 NHANES
use "$dd/nhanes_bmi.dta", clear
local xs age ChildSex black mexam pir200_plus WIC Food_Stamp fsdchbi AnyIns RefSex RefAge
foreach v of local xs {
    quietly summarize `v'
    quietly replace `v' = (`v' - r(mean)) / r(sd)
}
rename School_meal z
rename BMI y
teffects ra (y `xs') (z), ate
scalar t_reg = _b[ATE:r1vs0.z]
teffects ipw (y) (z `xs', logit), ate
scalar t_hajek = _b[ATE:r1vs0.z]
teffects aipw (y `xs') (z `xs', logit), ate
scalar t_dr = _b[ATE:r1vs0.z]
mata: z = st_data(., "z"); y = st_data(., "y"); n = rows(z)
mata: X1 = (J(n, 1, 1), st_data(., tokens(st_local("xs")))); I = dn_draws("ch12_boot", 1000, n) :+ 1
foreach lab in full trunc {
    local lo = cond("`lab'" == "full", 0, 0.1)
    mata: P = os_est(z, y, X1, `lo', 1 - `lo'); SE = os_boot(z, y, X1, I, `lo', 1 - `lo'); st_matrix("P", P); st_matrix("SE", SE)
    matrix list P
    if "`lab'" == "full" {
        display "teffects: " t_reg " " t_hajek " " t_dr
        matrix P[1, 1] = t_reg
        matrix P[1, 3] = t_hajek
        matrix P[1, 4] = t_dr
    }
    pnum sec12_3_nhanes_`lab' reg P[1,1] HT P[1,2] Hajek P[1,3] DR P[1,4] reg_se SE[1,1] HT_se SE[1,2] Hajek_se SE[1,3] DR_se SE[1,4]
}
parity_close
