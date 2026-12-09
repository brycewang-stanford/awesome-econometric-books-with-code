* Rosenbaum, Design of Observational Studies, Chapter 3 (sensitivity for pairs).
* Needs rbounds (SSC).
clear all
do dos_setup.do
parity_open ch03

import delimited using "$csv/werfel.csv", clear asdouble
gen double d = serpc_p - cerpc_p
rbounds d, gamma(3)
prb ex3_5_senwilcox

* amplification: Delta = (Gamma*Lambda - 1)/(Lambda - Gamma)
pnum ex3_6_amplify lam5 (3*5-1)/(5-3) lam58 (3*5.8-1)/(5.8-3) lam7 (3*7-1)/(7-3)

signrank d = 0
psc ex3_5_g1_signrank r(z)
rbounds d, gamma(1)
prb ex3_5_g1_hl

* Section 3.9: the exact bound. Under the upper bound pair i is positive with
* probability Gamma/(1+Gamma), independently; the signed-rank statistic (twice
* the average ranks of |d|, integers) has the convolution of these laws.
egen double rk = rank(abs(d))
mata:
real scalar senw_exact(real colvector d, real colvector rk, real scalar g)
{
    real colvector r, f, h
    real scalar p, t, i
    r = round(2 :* rk)
    p = g / (1 + g)
    t = sum(r :* (d :> 0))
    f = 1
    for (i = 1; i <= rows(r); i++) {
        h = J(rows(f) + r[i], 1, 0)
        h[|1 \ rows(f)|] = h[|1 \ rows(f)|] + (1 - p) :* f
        h[|r[i] + 1 \ rows(f) + r[i]|] = h[|r[i] + 1 \ rows(f) + r[i]|] + p :* f
        f = h
    }
    return(sum(f[|t + 1 \ rows(f)|]))
}
D = st_data(., "d"); RK = st_data(., "rk")
st_numscalar("e1", senw_exact(D, RK, 1))
st_numscalar("e2", senw_exact(D, RK, 2))
st_numscalar("e3", senw_exact(D, RK, 3))
end
pnum ex3_9_exact g1 scalar(e1) g2 scalar(e2) g3 scalar(e3)

import delimited using "$csv/lead.csv", clear asdouble
rbounds dif, gamma(1 2)
prb ex3_43_lead
matrix M = r(outmat)
* two-sided: twice the smaller one-sided bound
pnum ex3_43_lead_p2 g1 2*M[1,2] g2 2*M[2,2]
parity_close
