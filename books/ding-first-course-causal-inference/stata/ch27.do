* Ding, Chapter 27 -- Stata reference run (Baron-Kenny with HC3).
clear all
do dn_setup.do
parity_open ch27
mata:
real rowvector bk(real colvector Z, real colvector M, real colvector Y, real matrix X)
{
    real colvector a, c
    real matrix Va, Vc
    a = .; Va = .; c = .; Vc = .
    dn_ols(M, (J(rows(Z), 1, 1), Z, X), "hc3", a, Va)
    dn_ols(Y, (J(rows(Z), 1, 1), Z, M, X), "hc3", c, Vc)
    return((c[2], c[3] * a[2], sqrt(Vc[2, 2]), sqrt(Vc[3, 3] * a[2]^2 + c[3]^2 * Va[2, 2])))
}
end
local i = 0
foreach lab in 11 10 00 {
    local ++i
    local zm = substr("`lab'", 1, 1)
    local my = substr("`lab'", 2, 1)
    mata: U = dn_draws("ch27_sim`lab'", 1000, 200); XX = dn_draws("ch27_sim`lab'", 1000, 200, 200000); EM = dn_draws("ch27_sim`lab'", 1000, 200, 400000); EY = dn_draws("ch27_sim`lab'", 1000, 200, 600000)
    mata: R = J(1000, 4, .)
    mata: for (r = 1; r <= 1000; r++) { Z = (U[r, .] :< 0.5)'; M = `zm' * Z + XX[r, .]' + EM[r, .]'; Y = Z + `my' * M + XX[r, .]' + EY[r, .]'; R[r, .] = bk(Z, M, Y, XX[r, .]'); }
    mata: m = mean(R); s = sqrt(diagonal(variance(R)))'; st_matrix("S", (m, s))
    pnum sec27_4_sim`lab' nde_mean S[1,1] nde_sd S[1,5] nde_se S[1,3] nie_mean S[1,2] nie_sd S[1,6] nie_se S[1,4]
}

use "$dd/jobsdata.dta", clear
local xv econ_hard depress1 sex age
foreach f in occp marital nonwhite educ income {
    quietly tabulate `f', generate(`f'_)
    drop `f'_1
    unab more : `f'_*
    local xv `xv' `more'
}
regress job_seek treat `xv', vce(hc3)
scalar a = _b[treat]
scalar va = _se[treat]^2
regress depress2 treat job_seek `xv', vce(hc3)
pnum sec27_5_jobs nde _b[treat] nie _b[job_seek]*scalar(a) nde_se _se[treat] nie_se sqrt(_se[job_seek]^2*scalar(a)^2+_b[job_seek]^2*scalar(va))
parity_close
