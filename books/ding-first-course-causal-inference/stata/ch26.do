* Ding, Chapter 26 -- Stata reference run; bootstrap over the shared resamples.
clear all
do dn_setup.do
parity_open ch26
mata:
real rowvector sace01(real colvector Z, real colvector M, real colvector Y)
{
    real scalar pM1, pM0, mu11, mu01, pi11, pi00, pi10
    pM1 = mean(select(M, Z :== 1)); pM0 = mean(select(M, Z :== 0))
    mu11 = mean(select(Y, Z :== 1 :& M :== 1)); mu01 = mean(select(Y, Z :== 0 :& M :== 1))
    pi11 = pM0; pi00 = 1 - pM1; pi10 = 1 - pi11 - pi00
    return((((pi11 + pi10) * mu11 - pi10) / pi11 - mu01, (pi11 + pi10) * mu11 / pi11 - mu01))
}
// logit coefficients by Newton from b = 0 with glm()'s stopping rule (as
// dnfit.logit_coef); invsym() leaves aliased columns at 0
real colvector logit_b(real matrix X, real colvector z)
{
    real colvector b, p
    real scalar it, dev, dold
    b = J(cols(X), 1, 0); dold = .
    for (it = 1; it <= 25; it++) {
        p = invlogit(X * b)
        b = b + invsym(cross(X, p :* (1 :- p), X)) * cross(X, z - p)
        p = rowmin((rowmax((invlogit(X * b), J(rows(X), 1, 1e-300))), J(rows(X), 1, 1 - 1e-16)))
        dev = -2 * sum(z :* ln(p) + (1 :- z) :* ln(1 :- p))
        if (dold < . & abs(dev - dold) / (abs(dev) + 0.1) < 1e-8) break
        dold = dev
    }
    return(b)
}
real rowvector psw(real colvector Z, real colvector M, real colvector Y, real matrix X1)
{
    real scalar pi10
    real colvector ps, t, c
    t = selectindex(Z :== 1); c = selectindex(Z :== 0)
    pi10 = mean(M[t])
    ps = invlogit(X1 * logit_b(X1[t, .], M[t]))
    return((mean(select(Y, Z :== 1 :& M :== 1)) - mean(Y[c] :* ps[c]) / pi10,
            mean(select(Y, Z :== 1 :& M :== 0)) - mean(Y[c] :* (1 :- ps[c])) / (1 - pi10)))
}
end

* 26.3 Yang and Small
mata: Z = J(431, 1, 1) \ J(429, 1, 0); M = J(322, 1, 1) \ J(109, 1, 0) \ J(277, 1, 1) \ J(152, 1, 0)
mata: Y = J(54, 1, 1) \ J(268, 1, 0) \ J(109, 1, .) \ J(59, 1, 1) \ J(218, 1, 0) \ J(152, 1, .)
mata: est = sace01(Z, M, Y); I = dn_draws("ch26_sace_boot", 1000, 860) :+ 1; B = J(1000, 2, .)
mata: for (b = 1; b <= 1000; b++) B[b, .] = sace01(Z[I[b, .]'], M[I[b, .]'], Y[I[b, .]'])
mata: se = sqrt(diagonal(variance(B)))'; st_matrix("E", (est, se))
pnum sec26_3_sace lower E[1,1] upper E[1,2] se_lower E[1,3] se_upper E[1,4]

* 26.4 JOBS II, principal score weighting
use "$dd/jobsdata.dta", clear
local xv sex age
foreach f in marital nonwhite educ income {
    quietly tabulate `f', generate(`f'_)
    drop `f'_1
    unab more : `f'_*
    local xv `xv' `more'
}
logit comply `xv' if treat == 1
mata: Zj = st_data(., "treat"); Mj = st_data(., "comply"); Yj = st_data(., "job_seek"); X1 = J(rows(Zj), 1, 1), st_data(., tokens(st_local("xv")))
mata: est = psw(Zj, Mj, Yj, X1); I = dn_draws("ch26_psw_boot", 500, rows(Zj)) :+ 1; B = J(500, 2, .)
mata: for (b = 1; b <= 500; b++) B[b, .] = psw(Zj[I[b, .]'], Mj[I[b, .]'], Yj[I[b, .]'], X1[I[b, .]', .])
mata: se = sqrt(diagonal(variance(B)))'; st_matrix("E", (est, se))
pnum sec26_4_psw tau10 E[1,1] tau00 E[1,2] se10 E[1,3] se00 E[1,4]
parity_close
