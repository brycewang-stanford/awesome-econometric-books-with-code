* Ding, Chapter 4 -- Stata reference run (reads the draws of ch04_neymanian_inference.py).
clear all
do dn_setup.do
parity_open ch04

mata:
n = 100; n1 = 60; n0 = 40; MC = 10000
void summ(real colvector y1, real colvector y0, real matrix Z, string scalar id)
{
    real colvector m1, m0, v1, v0, t, v, cover
    real scalar tau
    m1 = Z * y1 / 60
    m0 = (1 :- Z) * y0 / 40
    v1 = (Z * (y1:^2) - 60 * m1:^2) / 59
    v0 = ((1 :- Z) * (y0:^2) - 40 * m0:^2) / 39
    t = m1 - m0
    v = v1 / 60 + v0 / 40
    tau = mean(y1) - mean(y0)
    cover = (t - 1.96 * sqrt(v) :<= tau) :& (t + 1.96 * sqrt(v) :>= tau)
    st_numscalar("r_bias", mean(t) - tau)
    st_numscalar("r_var", variance(t))
    st_numscalar("r_estvar", mean(v))
    st_numscalar("r_cover", mean(cover))
}
y0 = dn_draws("ch04_a", 100, 1)
sh = dn_draws("ch04_a", 100, 1, 100) :+ 1
y1 = y0 :+ 1
ys = sort(y0, 1)
summ(y1, y0, dn_draws("ch04_a", MC, 100, 200), "constant")
end
pnum sec4_5_constant bias r_bias var r_var est_var r_estvar cover r_cover
mata: summ(y1, ys, dn_draws("ch04_a", MC, 100, 200 + MC*100), "negative")
pnum sec4_5_negative bias r_bias var r_var est_var r_estvar cover r_cover
mata: summ(y1, ys[sh], dn_draws("ch04_a", MC, 100, 200 + 2*MC*100), "uncorrelated")
pnum sec4_5_uncorrelated bias r_bias var r_var est_var r_estvar cover r_cover

mata:
off = 0
B = J(1, 3, .)
for (j = 1; j <= 3; j++) {
    eps = dn_draws("ch04_b", 100, 1, off); off = off + 100
    e   = dn_draws("ch04_b", 100, 1, off); off = off + 100
    c   = dn_draws("ch04_b", 100, 1, off); off = off + 100
    Z   = dn_draws("ch04_b", MC, 100, off); off = off + MC*100
    y0h = (1 :- eps) :* e + eps :* c
    summ(y0h :+ 1, y0h, Z, "heavy")
    B[j] = st_numscalar("r_bias")
}
st_numscalar("b1", B[1]); st_numscalar("b2", B[2]); st_numscalar("b3", B[3])
end
pnum sec4_5_heavy bias1 b1 bias3 b2 bias5 b3

use "$dd/lalonde.dta", clear
ttest re78, by(treat) unequal
pnum sec4_5_neyman est -(r(mu_1)-r(mu_2)) se r(se)
regress re78 treat
pex sec4_5_ols
regress re78 treat, vce(hc3)
pcoef sec4_5_hc3 treat
regress re78 treat, vce(robust)
hc0
pcoef sec4_5_hc0 treat
regress re78 treat, vce(hc2)
pcoef sec4_5_hc2 treat
parity_close
