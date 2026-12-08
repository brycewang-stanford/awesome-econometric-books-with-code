* Gerber and Green, Field Experiments, Chapter 3 (ch03.do).
* Run ../ch03_sampling_distributions.py first: it writes the assignment files.
clear all
do gg_setup.do
parity_open ch03

* Box 3.7: donations
import delimited using "$data/GerberGreenBook_Chapter3_Donations.csv", clear asdouble
regress y z
pex ex3_7_ols
ttest y, by(z) unequal
pttest ex3_7_ttest_welch
ttest y, by(z)
pttest ex3_7_ttest_pooled
mata: Y = st_data(., "y"); Z = st_data(., "z")
import delimited using "$sim/ch03_donations_perms.csv", clear
mata:
P = st_data(., .)
obs = (Z' * Y) / sum(Z) - ((1 :- Z)' * Y) / sum(1 :- Z)
est = (P * Y) :/ rowsum(P) - ((1 :- P) * Y) :/ rowsum(1 :- P)
tol = 1e-12 * max((1, abs(obs)))
st_numscalar("obs", obs); st_numscalar("k", rows(est))
st_numscalar("pg", mean(est :>= obs - tol)); st_numscalar("p2", mean(abs(est) :>= abs(obs) - tol))
st_numscalar("sd", sqrt(variance(est)))
end
pnum ex3_7_ri observed obs n_perms k p_greater pg p_two p2 sd sd

* Figure 3.1: complete and blocked random assignment
mata:
Y0 = (0,1,2,4,4,6,6,9,14,15,16,16,17,18)'
Y1 = (0,0,1,2,0,0,2,3,12,9,8,15,5,17)'
blk = (J(8,1,1) \ J(6,1,2))
w1 = (blk :== 1) * 8/2 + (blk :== 2) * 6/2
w0 = (blk :== 1) * 8/6 + (blk :== 2) * 6/4
end
foreach design in complete blocked {
    import delimited using "$sim/ch03_fig1_`design'.csv", clear
    mata: P = st_data(., .)
    if "`design'" == "complete" {
        mata: est = ((Y1' * P) :/ colsum(P) - (Y0' * (1 :- P)) :/ colsum(1 :- P))'
    }
    else {
        mata: est = (((Y1 :* w1)' * P) :/ (w1' * P) - ((Y0 :* w0)' * (1 :- P)) :/ (w0' * (1 :- P)))'
    }
    mata: st_numscalar("k", rows(est)); st_numscalar("mu", mean(est)); st_numscalar("sd", sqrt(variance(est)))
    mata: st_numscalar("npos", sum(est :> 0)); st_numscalar("spos", mean(est :> 0))
    pnum ex3_1_`design' n k mean mu sd sd n_pos npos share_pos spos
}

* Arceneaux (2005): clustered assignment in Kansas City
use "$data/Arceneaux_AAAPSSsubset_2005.dta", clear
sort unit, stable
regress treatment v_p2003-v_s1996
psc ex3_6_arc_balance_f e(F)
local fobs = e(F)
regress vote03 treatment
pex ex3_6_arc_ols
local ate = _b[treatment]
regress vote03 treatment, vce(cluster unit)
pex ex3_6_arc_cluster
* Horvitz-Thompson difference in totals, assignment probability 14/28
quietly count
local N = r(N)
gen double yt = vote03 * treatment / 0.5
gen double yc = vote03 * (1 - treatment) / 0.5
quietly summarize yt
local st = r(sum)
quietly summarize yc
psc ex3_6_arc_ht (`st' - r(sum)) / `N'
local htobs = (`st' - r(sum)) / `N'
* cluster sizes, outcome totals and covariate totals by precinct
mata:
X = st_data(., "v_p2003 v_m2003 v_g2002 v_p2002 v_m2002 v_s2001 v_g2000 v_p2000 v_m2000 v_s1999 v_m1999 v_g1998 v_m1998 v_s1998 v_m1997 v_s1997 v_g1996 v_p1996 v_m1996 v_s1996")
y = st_data(., "vote03"); u = st_data(., "unit")
N = rows(X); k = cols(X)
X = X :- mean(X)
info = panelsetup(u, 1)
G = rows(info)
nc = J(G, 1, .); Sc = J(G, 1, .); XR = J(k, G, .)
for (g = 1; g <= G; g++) {
    nc[g] = info[g, 2] - info[g, 1] + 1
    Sc[g] = sum(y[|info[g, 1] \ info[g, 2]|])
    XR[., g] = colsum(X[|info[g, 1], 1 \ info[g, 2], k|])'
}
M = XR' * invsym(X' * X) * XR
end
import delimited using "$sim/ch03_arc_draws.csv", clear
mata:
V = st_data(., .)
R = rows(V)
n1 = V * nc
S1 = V * Sc
est = S1 :/ n1 - (sum(Sc) :- S1) :/ (N :- n1)
ate = strtoreal(st_local("ate")); tol = 1e-12 * max((1, abs(ate)))
st_numscalar("pless", mean(est :<= ate + tol)); st_numscalar("ptwo", mean(abs(est) :>= abs(ate) - tol))
ht = (S1 :/ 0.5 - (sum(Sc) :- S1) :/ 0.5) / N
hto = strtoreal(st_local("htobs")); tol = 1e-12 * max((1, abs(hto)))
st_numscalar("pht", mean(abs(ht) :>= abs(hto) - tol))
ess = rowsum((V * M) :* V)
tss = n1 - n1:^2 / N
F = (ess / k) :/ ((tss - ess) / (N - k - 1))
fo = strtoreal(st_local("fobs")); tol = 1e-12 * max((1, abs(fo)))
st_numscalar("pf", mean(F :>= fo - tol))
end
psc ex3_6_arc_balance_ri pf
psc ex3_6_arc_ri_less pless
psc ex3_6_arc_ri_two ptwo
psc ex3_6_arc_ht_ri pht

parity_close
