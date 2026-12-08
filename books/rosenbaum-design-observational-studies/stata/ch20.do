* Rosenbaum, Design of Observational Studies, Chapter 20 (evidence factors:
* tannery, antineoplastic). The separable bound of
* sensitivitymult::separable1v and the stratified permutation moments at
* Gamma = 1 are written in Mata below.
clear all
do dos_setup.do
parity_open ch20

mata:
// ranks within each row (average ranks for ties)
real matrix rowranks(real matrix Y)
{
    real matrix R
    real scalar i, j, k
    R = J(rows(Y), cols(Y), 0)
    for (i = 1; i <= rows(Y); i++) {
        for (j = 1; j <= cols(Y); j++) {
            R[i, j] = 1
            for (k = 1; k <= cols(Y); k++) {
                if (k != j) R[i, j] = R[i, j] + (Y[i, k] < Y[i, j]) + .5 * (Y[i, k] == Y[i, j])
            }
        }
    }
    return(R)
}
// separable bound (Gastwirth, Krieger and Rosenbaum 2000) as in
// sensitivitymult::separable1v: column 1 holds the treated unit's score;
// returns (p, deviate, T, E, V)
real rowvector separable(real matrix S, real scalar g)
{
    real scalar i, a, m, mu, va, mumax, vamax, t, e, v, den
    real colvector q
    t = 0; e = 0; v = 0
    for (i = 1; i <= rows(S); i++) {
        q = sort(S[i, .]', 1)
        m = rows(q)
        mumax = . ; vamax = .
        for (a = 1; a <= m - 1; a++) {
            den = a + g * (m - a)
            mu = (sum(q[1::a]) + g * sum(q[(a+1)::m])) / den
            va = (sum(q[1::a]:^2) + g * sum(q[(a+1)::m]:^2)) / den - mu^2
            if (mumax == . | mu > mumax) {
                mumax = mu; vamax = va
            }
            else if (mu == mumax) vamax = max((vamax, va))
        }
        t = t + S[i, 1]; e = e + mumax; v = v + vamax
    }
    return((1 - normal((t - e) / sqrt(v)), (t - e) / sqrt(v), t, e, v))
}
// exact permutation moments of the stratified sum of scores at Gamma = 1
real rowvector strat1(real colvector q, real colvector z, real colvector s)
{
    real scalar t, e, v, k, n, m
    real colvector u, w, qk
    u = uniqrows(s)
    t = sum(q :* z); e = 0; v = 0
    for (k = 1; k <= rows(u); k++) {
        w = selectindex(s :== u[k])
        qk = q[w]; n = rows(qk); m = sum(z[w])
        e = e + m * mean(qk)
        v = v + m * (n - m) / (n * (n - 1)) * sum((qk :- mean(qk)):^2)
    }
    return((1 - normal((t - e) / sqrt(v)), (t - e) / sqrt(v), t, e, v))
}
void efterms(string scalar id, real matrix R)
{
    real scalar k
    for (k = 1; k <= rows(R); k++) {
        st_local("args", st_local("args") + sprintf(" p_%g %21.0g dev_%g %21.0g exp_%g %21.0g var_%g %21.0g",
            k, R[k, 1], k, R[k, 2], k, R[k, 4], k, R[k, 5]))
    }
    st_local("args", st_local("args") + sprintf(" t %21.0g", R[1, 3]))
}
end

import delimited using "$csv/tannery.csv", clear asdouble
mata:
Y = st_data(., ("e1mtm", "e2mtm", "cmtm"))
R3 = rowranks(Y)
R2 = rowranks(Y[., 1..2])
st_local("c", strofreal(sum(R3[., 3])))
st_local("e2", strofreal(sum(R2[., 2])))
// factor 1: ranks of -y in (C, E2, E1); factor 2: ranks of -y in (E2, E1)
S1 = rowranks(-Y[., (3, 2, 1)])
S2 = rowranks(-Y[., (2, 1)])
F1 = separable(S1, 1) \ separable(S1, 6) \ separable(S1, 7)
F2 = separable(S2, 1) \ separable(S2, 1.7) \ separable(S2, 2)
st_local("args", ""); efterms("f1", F1); st_local("a1", st_local("args"))
st_local("args", ""); efterms("f2", F2); st_local("a2", st_local("args"))
st_local("fg1", sprintf("%21.0g", chi2tail(4, -2 * ln(F1[1, 1] * F2[1, 1]))))
st_local("fg72", sprintf("%21.0g", chi2tail(4, -2 * ln(F1[3, 1] * F2[3, 1]))))
end
pnum ex20_1_tannery_ranksum c `c' dev (`c'-60)/sqrt(20) e2 `e2'
pnum ex20_1_tannery_f1 `a1'
pnum ex20_1_tannery_f2 `a2'
pnum ex20_1_tannery_fisher g1 `fg1' g72 `fg72'

import delimited using "$csv/antineoplastic.csv", clear asdouble
egen double med = median(tailmoment), by(str)
gen double cen = tailmoment - med
egen double y = rank(cen)
encode str, gen(block)
mata:
q = st_data(., "y"); z1 = st_data(., "z1"); s = st_data(., "block")
st_local("args", ""); efterms("a1", strat1(q, z1, s)); st_local("a1", st_local("args"))
w = selectindex(st_data(., "f2") :== 1)
z2 = st_data(., "z2")
st_local("args", ""); efterms("a2", strat1(q[w], z2[w], s[w])); st_local("a2", st_local("args"))
end
pnum ex20_2_antineo_f1 `a1'
pnum ex20_2_antineo_f2 `a2'
parity_close
