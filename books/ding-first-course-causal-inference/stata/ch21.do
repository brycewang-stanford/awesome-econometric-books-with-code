* Ding, Chapter 21 -- Stata reference run on the draws of
* ch21_instrumental_variables_experiments.py. A Wald estimate with a zero
* first stage is missing in Mata (infinite in NumPy); both summarise the rest.
clear all
do dn_setup.do
parity_open ch21

mata:
// one sample of a design: compliers 1..nc, always-takers next na, never-takers the rest
void design(real scalar nc, real scalar na, real colvector e0, real colvector e1,
            real colvector u, real colvector Z, real colvector D, real colvector Y,
            real colvector Y0, real colvector Y1)
{
    real scalar n, nn
    real colvector D0, D1
    n = rows(e0); nn = n - nc - na
    D0 = J(nc, 1, 0) \ J(na, 1, 1) \ J(nn, 1, 0)
    D1 = J(nc, 1, 1) \ J(na, 1, 1) \ J(nn, 1, 0)
    Y0 = (J(nc, 1, 1) \ J(na, 1, 0) \ J(nn, 1, 2)) + e0
    Y1 = Y0
    Y1[1::nc] = 3 :+ e1[1::nc]
    Z = u :< 0.5
    D = Z :* D1 + (1 :- Z) :* D0
    Y = Z :* Y1 + (1 :- Z) :* Y0
}
real rowvector wald(real colvector z, real colvector d, real colvector y)
{
    real scalar td, ty
    td = sum(z :* d) / sum(z) - sum((1 :- z) :* d) / sum(1 :- z)
    ty = sum(z :* y) / sum(z) - sum((1 :- z) :* y) / sum(1 :- z)
    return((td, ty, ty / td))
}
real scalar neyman_t(real colvector z, real colvector a)
{
    real colvector i1, i0
    i1 = selectindex(z); i0 = selectindex(1 :- z)
    return((mean(a[i1]) - mean(a[i0])) / sqrt(variance(a[i1]) / rows(i1) + variance(a[i0]) / rows(i0)))
}
real scalar delta_se(real colvector z, real colvector d, real colvector y)
{
    real rowvector w
    real colvector a, i1, i0
    w = wald(z, d, y)
    a = y - d * w[3]
    i1 = selectindex(z); i0 = selectindex(1 :- z)
    return(sqrt(variance(a[i1]) / rows(i1) + variance(a[i0]) / rows(i0)) / abs(w[1]))
}
real scalar lin_coef(real colvector z, real colvector v, real matrix X)
{
    real matrix A
    A = J(rows(z), 1, 1), z, X, z :* X
    return((invsym(cross(A, A)) * cross(A, v))[2])
}
real scalar iv_lin(real colvector z, real colvector d, real colvector y, real matrix X)
{
    real matrix Xs
    Xs = dn_scale(X)
    return(lin_coef(z, y, Xs) / lin_coef(z, d, Xs))
}
real rowvector summ(real colvector est, real colvector se)
{
    real colvector ok
    ok = selectindex(est :< .)
    return((mean(est[ok]), sqrt(variance(est[ok])), mean(se[ok]), rows(est) - rows(ok)))
}
end

* 21.4 Wald estimates over 2000 samples
local i = 0
foreach lab in 05 02 01 {
    local ++i
    local nc = word("100 40 20", `i')
    local na = word("50 80 80", `i')
    mata: E0 = dn_draws("ch21_wald`lab'", 2000, 200); E1 = dn_draws("ch21_wald`lab'", 2000, 200, 400000); U = dn_draws("ch21_wald`lab'", 2000, 200, 800000)
    mata: R = J(2000, 2, .)
    mata: for (r = 1; r <= 2000; r++) { design(`nc', `na', E0[r, .]', E1[r, .]', U[r, .]', Z = ., D = ., Y = ., Y0 = ., Y1 = .); R[r, 1] = wald(Z, D, Y)[3]; R[r, 2] = delta_se(Z, D, Y); }
    mata: S = summ(R[., 1], R[., 2]); st_matrix("S", S)
    pnum sec21_4_wald`lab' mean S[1,1] sd S[1,2] delta_se S[1,3] n_inf S[1,4]
}

* the same with two covariates, Lin's adjustment, 200 samples
local i = 0
foreach lab in 05 02 01 {
    local ++i
    local nc = word("100 40 20", `i')
    local na = word("50 80 80", `i')
    mata: XX = dn_draws("ch21_lin`lab'", 40000, 2); E0 = dn_draws("ch21_lin`lab'", 200, 200, 80000); E1 = dn_draws("ch21_lin`lab'", 200, 200, 120000); U = dn_draws("ch21_lin`lab'", 200, 200, 160000)
    mata: R = J(200, 1, .)
    mata: for (r = 1; r <= 200; r++) { Xr = XX[((r - 1) * 200 + 1)::(r * 200), .]; design(`nc', `na', E0[r, .]', E1[r, .]', U[r, .]', Z = ., D = ., Y = ., Y0 = ., Y1 = .); Y0 = Y0 + Xr * (1 \ -1); Y1 = Y0; Y1[1::`nc'] = 3 :+ E1[r, 1::`nc']' + Xr[1::`nc', .] * (-1 \ 1); Y = Z :* Y1 + (1 :- Z) :* Y0; R[r] = iv_lin(Z, D, Y, Xr); }
    mata: st_numscalar("m", mean(R)); st_numscalar("s", sqrt(variance(R)))
    pnum sec21_4_lin`lab' mean scalar(m) sd scalar(s)
}

* 21.5 FAR confidence sets, one sample per design
local i = 0
foreach lab in 05 02 01 {
    local ++i
    local nc = word("100 40 20", `i')
    local na = word("50 80 80", `i')
    local lo = word("0 -4 -10", `i')
    local hi = word("5 30 25", `i')
    mata: E = dn_draws("ch21_far`lab'", 3, 200); design(`nc', `na', E[1, .]', E[2, .]', E[3, .]', Z = ., D = ., Y = ., Y0 = ., Y1 = .)
    mata: grid = round(`lo' :+ (0..round((`hi' - `lo') * 1000)) :/ 1000, 0.001); p = J(1, cols(grid), .)
    mata: for (k = 1; k <= cols(grid); k++) p[k] = 2 * normal(-abs(neyman_t(Z, Y - grid[k] * D)))
    mata: keep = grid[selectindex(p :>= 0.05)]; st_numscalar("l", min(keep)); st_numscalar("u", max(keep))
    pnum sec21_5_far`lab' lower scalar(l) upper scalar(u)
}

* 21.6 JOBS II
use "$dd/jobsdata.dta", clear
ivregress 2sls job_seek (comply = treat)
scalar iv_b = _b[comply]
local xv sex age
foreach f in marital nonwhite educ income {
    quietly tabulate `f', generate(`f'_)
    drop `f'_1
    unab more : `f'_*
    local xv `xv' `more'
}
display "`xv'"
mata: z = st_data(., "treat"); d = st_data(., "comply"); y = st_data(., "job_seek"); X = st_data(., tokens(st_local("xv")))
mata: I = dn_draws("ch21_jobs_boot", 1000, rows(z)) :+ 1; B = J(1000, 2, .)
mata: for (b = 1; b <= 1000; b++) { i = I[b, .]'; B[b, 1] = wald(z[i], d[i], y[i])[3]; B[b, 2] = iv_lin(z[i], d[i], y[i], dn_scale(X)[i, .]); }
mata: st_numscalar("cace", wald(z, d, y)[3]); st_numscalar("dse", delta_se(z, d, y)); st_numscalar("bse", sqrt(variance(B[., 1]))); st_numscalar("lc", iv_lin(z, d, y, X)); st_numscalar("lse", sqrt(variance(B[., 2])))
display "ivregress: " iv_b "  Wald: " cace
pnum sec21_6_jobs cace iv_b delta_se scalar(dse) boot_se scalar(bse) lin_cace scalar(lc) lin_se scalar(lse)

* FAR sets: Neyman's test, and Lin's estimator with the super-population se (HC3)
mata:
Xs = dn_scale(X); n = rows(z); p = cols(Xs)
grid = round(-0.2 :+ (0..600) :/ 1000, 0.001); p0 = J(1, 601, .); px = J(1, 601, .)
for (k = 1; k <= 601; k++) {
    a = y - grid[k] * d
    p0[k] = 2 * normal(-abs(neyman_t(z, a)))
    bb = .; VV = .
    dn_ols(a, (J(n, 1, 1), z, Xs, z :* Xs), "hc3", bb, VV)
    inter = bb[(p + 3)::(2 * p + 2)]
    px[k] = 2 * normal(-abs(bb[2] / sqrt(VV[2, 2] + inter' * variance(Xs) * inter / n)))
}
k0 = grid[selectindex(p0 :>= 0.05)]; kx = grid[selectindex(px :>= 0.05)]
st_numscalar("l0", min(k0)); st_numscalar("u0", max(k0)); st_numscalar("lx", min(kx)); st_numscalar("ux", max(kx))
end
pnum sec21_6_far lower scalar(l0) upper scalar(u0) lower_x scalar(lx) upper_x scalar(ux)
parity_close
