* Ding, Chapter 29 -- Stata reference run on the draws of ch29_time_varying_treatment.py.
clear all
do dn_setup.do
parity_open ch29
mata:
real rowvector est29(real colvector z1, real colvector z2, real colvector x0, real colvector x1, real colvector y)
{
    real colvector one, by, bx, e1, e2, w11, w00
    real matrix A
    one = J(rows(y), 1, 1)
    A = one, z2, z1, x1, x0
    by = invsym(cross(A, A)) * cross(A, y)
    A = one, z1, x0
    bx = invsym(cross(A, A)) * cross(A, x1)
    e1 = dn_logit(z1, (one, x0))
    e2 = dn_logit(z2, (one, z1, x1, x0))
    w11 = z1 :* z2 :/ e1 :/ e2
    w00 = (1 :- z1) :* (1 :- z2) :/ (1 :- e1) :/ (1 :- e2)
    return((by[2] + by[3] + by[4] * bx[2], sum(w11 :* y) / sum(w11) - sum(w00 :* y) / sum(w00)))
}
end
foreach lab in no_u u {
    local um = cond("`lab'" == "u", 1, 0)
    mata: R = 500; n = 2000; E = J(R, 2, .)
    mata: X0 = dn_draws("ch29_`lab'", R, n); U1 = dn_draws("ch29_`lab'", R, n, R * n); EX1 = dn_draws("ch29_`lab'", R, n, 2 * R * n); U2 = dn_draws("ch29_`lab'", R, n, 3 * R * n); EY = dn_draws("ch29_`lab'", R, n, 4 * R * n); UM = dn_draws("ch29_`lab'", R, n, 5 * R * n)
    mata: for (r = 1; r <= R; r++) { x0 = X0[r, .]'; z1 = U1[r, .]' :< invlogit(x0); x1 = z1 + x0 + `um' * UM[r, .]' + EX1[r, .]'; z2 = U2[r, .]' :< invlogit(-0.5 :+ z1 + x1 + 0.5 * x0); y = z2 + z1 + x1 + x0 + `um' * UM[r, .]' + EY[r, .]'; E[r, .] = est29(z1, z2, x0, x1, y); }
    mata: st_matrix("S", (mean(E), sqrt(diagonal(variance(E)))'))
    pnum sec29_3_`lab' mean1 S[1,1] mean2 S[1,2] sd1 S[1,3] sd2 S[1,4]
}
parity_close
