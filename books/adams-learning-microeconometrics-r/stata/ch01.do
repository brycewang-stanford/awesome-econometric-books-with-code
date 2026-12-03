* Adams, Learning Microeconometrics with R -- Chapter 1, OLS (ch01.do).
* The simulated draws are the ones ch01_ols.py writes to $adm/sim.
clear all
do adm_setup.do
parity_open ch01

import delimited "$adm/sim/ch01_sim.csv", asdouble clear
gen double y = 2 + 3*x + u
quietly summarize y if x > 0.95
scalar m1 = r(mean)
quietly summarize y if x < 0.05
pnum sec1_2_avg diff m1-r(mean)

quietly summarize y
scalar my = r(mean)
quietly summarize x
scalar mx = r(mean)
mata:
X = J(100, 1, 1), st_data(., "x")
y = st_data(., "y")
u = st_data(., "u")
bh = invsym(X'X)*X'y
be = invsym(X'X)*X'u
st_numscalar("a_mat", bh[1]); st_numscalar("b_mat", bh[2])
st_numscalar("a_err", be[1]); st_numscalar("b_err", be[2])
x = st_data(., "x")
st_numscalar("bls", (mean(x:*y) - 2*mean(x))/mean(x:*x))
end
pnum sec1_3_algebra b_hat (my-2)/mx a_mat a_mat b_mat b_mat a_err a_err b_err b_err
pnum sec1_4_ls b bls
regress y x
pex sec1_4_lm

* 1.5 simulation and bootstrap
mata:
xs = st_data(., "x"); ys = st_data(., "y")
end
preserve
import delimited "$adm/sim/ch01_mc_x.csv", asdouble clear
mata: MX = st_data(., .)
import delimited "$adm/sim/ch01_mc_u.csv", asdouble clear
mata: MU = st_data(., .)
import delimited "$adm/sim/ch01_bs.csv", asdouble clear
mata: IB = st_data(., .)
restore
mata:
K = cols(MX)
S = J(K, 2, .)
for (k = 1; k <= K; k++) {
    Xk = J(100, 1, 1), MX[., k]
    yk = 2 :+ 3*MX[., k] + MU[., k]
    S[k, .] = (invsym(Xk'Xk)*Xk'yk)'
}
B = J(K, 2, .)
for (k = 1; k <= K; k++) {
    ik = IB[., k]
    Xk = J(100, 1, 1), xs[ik]
    B[k, .] = (invsym(Xk'Xk)*Xk'ys[ik])'
}
for (j = 1; j <= 2; j++) {
    v = S[., j]
    st_matrix("R" + strofreal(j), (min(v), rq7(v, .25), rq7(v, .5), mean(v), rq7(v, .75), max(v)))
}
st_matrix("BS", (mean(B[., 1]), mean(B[., 2]), sqrt(variance(B[., 1])), sqrt(variance(B[., 2])), rq7(B[., 1], .025), rq7(B[., 1], .975), rq7(B[., 2], .025), rq7(B[., 2], .975)))
end
pnum sec1_5_sim_a min R1[1,1] q1 R1[1,2] med R1[1,3] mean R1[1,4] q3 R1[1,5] max R1[1,6]
pnum sec1_5_sim_b min R2[1,1] q1 R2[1,2] med R2[1,3] mean R2[1,4] q3 R2[1,5] max R2[1,6]
pnum sec1_5_bs mean_a BS[1,1] mean_b BS[1,2] sd_a BS[1,3] sd_b BS[1,4] lo_a BS[1,5] hi_a BS[1,6] lo_b BS[1,7] hi_b BS[1,8]

* 1.6 returns to schooling
import delimited "$adm/nls.csv", asdouble clear
destring lwage76 wage76, replace force
keep if !missing(lwage76)
regress lwage76 ed76
pex sec1_6_lm
quietly summarize wage76
pnum sec1_6_return ratio exp(log(r(mean))+_b[ed76])/r(mean)

parity_close
