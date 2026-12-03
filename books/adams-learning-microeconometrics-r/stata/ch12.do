* Adams, Learning Microeconometrics with R -- Appendix A, uncertainty (ch12.do).
* The simulated draws are the ones ch12_uncertainty.py writes to $adm/sim.
clear all
do adm_setup.do
parity_open ch12

mata:
real scalar log_norm(real colvector x, real scalar m, real scalar s)
    return(sum(lnnormalden((x :- m)/s) :- ln(s)))
real rowvector log_bin(real scalar n, real scalar p_hat, real rowvector p)
{
    real scalar k
    k = round(p_hat*n)
    return(lnfactorial(n) - lnfactorial(k) - lnfactorial(n - k) :+ k*ln(p) + (n - k)*ln(1 :- p))
}
end

* A.2 classical statistics
import delimited "$adm/sim/ch12_x.csv", asdouble clear
quietly summarize x
pnum sec12_2_sample mean r(mean) sd r(sd)
import delimited "$adm/sim/ch12_big.csv", asdouble clear
quietly summarize x
scalar sd_big = r(sd)
pnum sec12_2_big mean r(mean) sd r(sd)
pnum sec12_2_test crit sd_big*invnormal(0.05)/sqrt(10) p normal(sqrt(10)*(-3.49)/sd_big)

import delimited "$adm/sim/ch12_bs.csv", asdouble clear
mata: IB = st_data(., .)
import delimited "$adm/sim/ch12_est.csv", asdouble clear
mata: S = st_data(., .)
import delimited "$adm/sim/ch12_x1.csv", asdouble clear
mata:
x1 = st_data(., "x")
B = J(cols(IB), 1, .)
for (k = 1; k <= cols(IB); k++) B[k] = mean(x1[IB[., k]])
st_matrix("R", (mean(x1), mean(B), sqrt(variance(B))))

// A.3 uniform prior on 100 points
Th = 15*(1..100)/100 :- 10
h = J(1, 100, .)
for (k = 1; k <= 100; k++) h[k] = log_norm(x1, Th[k], 5)
g = exp(h :+ ln(1/100)); g = g/sum(g)
st_matrix("P", (sum(g:*Th), sum(select(g, Th :< 0))))

// A.4 empirical Bayes on the 500 samples
lo = min(S); hi = max(S)
Th2 = (hi - lo)*(1..300)/300 :+ lo
H = J(500, 300, .)
for (i = 1; i <= 500; i++) for (k = 1; k <= 300; k++) H[i, k] = log_norm(S[i, .]', Th2[k], 5)
LG = J(500, 1, ln(J(1, 300, 1/300)))
G0 = exp(H + LG)/sum(exp(H) + LG)
gn = colsum(G0)/sum(G0)
it = 0
do {
    Gm = exp(H + J(500, 1, ln(gn)))
    Gm = Gm/sum(Gm)
    g2 = colsum(Gm)/sum(Gm)
    d = sum(abs(g2 - gn))
    gn = g2
    it++
} while (d > 1e-3)
hx = J(1, 300, .)
for (k = 1; k <= 300; k++) hx[k] = log_norm(x1, Th2[k], 5)
gx = exp(hx + ln(gn)); gx = gx/sum(gx)
st_matrix("E", (it, sum(gn:*Th2), sum(gx:*Th2)))
end
pnum sec12_2_bootstrap mean_x1 R[1,1] mean R[1,2] sd R[1,3]
pnum sec12_3_posterior mean P[1,1] p_neg P[1,2]
pnum sec12_4_eb iterations E[1,1] prior_mean E[1,2] post_mean E[1,3]

* A.5 Jose Paciorek and the batting averages
import delimited "$adm/bat_ave.csv", varnames(1) asdouble rowrange(:1001) clear
mata:
ThB = (1..999)/1000
lg = ln(J(1, 999, 1/1000))
hjp = log_bin(3, 1/3, ThB)
gjp = exp(hjp + lg); gjp = gjp/sum(gjp)
st_matrix("J1", (sum(gjp:*ThB), sum(gjp[342..999])))
ab = st_data(., "ab"); ave = st_data(., "ave")
Hb = J(rows(ab), 999, .)
for (m = 1; m <= rows(ab); m++) Hb[m, .] = log_bin(round(ab[m]), ave[m], ThB)
G = exp(Hb + J(rows(ab), 1, lg))
G0 = G/sum(G)
go = exp(lg); gn = colsum(G0)/sum(G0)
it = 0
while (sum(abs(gn - go)) > 1e-3) {
    go = gn
    Gm = exp(Hb + J(rows(ab), 1, ln(go)))
    Gm = Gm:/rowsum(Gm)
    gn = colsum(Gm)/sum(Gm)
    it++
}
g2 = exp(hjp + ln(gn)); g2 = g2/sum(g2)
st_matrix("J2", (it, sum(gn:*ThB), sum(g2:*ThB), sum(g2[342..999])))
end
pnum sec12_5_jp post_mean J1[1,1] p_341 J1[1,2]
pnum sec12_5_eb iterations J2[1,1] prior_mean J2[1,2] post_mean J2[1,3] p_341 J2[1,4]

parity_close
