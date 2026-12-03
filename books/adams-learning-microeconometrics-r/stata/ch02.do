* Adams, Learning Microeconometrics with R -- Chapter 2, multiple regression (ch02.do).
* The simulated draws are the ones ch02_multiple_regression.py writes to $adm/sim.
clear all
do adm_setup.do
parity_open ch02

mata:
real colvector ols(real matrix X, real colvector y) return(lusolve(X'X, X'y))
real matrix olsm(real matrix X, real matrix Y) return(lusolve(X'X, X'Y))
real colvector dual(real matrix X, real matrix W, real colvector y) return(ols(X, y) - olsm(X, W)*ols(W, y))
end

* 2.2 long and short regression
import delimited "$adm/sim/ch02_sim.csv", asdouble clear
local k = 0
foreach alpha in 0 0.5 0.95 {
    local ++k
    gen double x`k' = (1-`alpha')*rx`k' + `alpha'*u_x
    gen double w`k' = (1-`alpha')*rw`k' + `alpha'*u_x
    gen double y`k' = 2 + 3*x`k' + 4*w`k' + u
}
regress y1 x1
pex sec2_2_lm1
regress y1 x1 w1
pex sec2_2_lm2
regress y2 x2
pex sec2_2_lm3
regress y2 x2 w2
pex sec2_2_lm4
regress y3 x3
pex sec2_2_lm5
regress y3 x3 w3
pex sec2_2_lm6

quietly correlate x1 w1, covariance
scalar cov1 = r(cov_12)
quietly correlate x2 w2, covariance
scalar cov2 = r(cov_12)
gen double xw1 = x1*w1
gen double xw2 = x2*w2
quietly summarize xw1
scalar s_xw1 = r(mean)
quietly summarize xw2
scalar s_xw2 = r(mean)
pnum sec2_2_cov cov1 cov1 cov2 cov2 xw1 s_xw1 xw2 s_xw2

* 2.3 multicollinearity
quietly correlate x3 u, covariance
scalar cxu = r(cov_12)
quietly correlate w3 u, covariance
scalar cwu = r(cov_12)
quietly summarize u
scalar mu = r(mean)
mata:
X2 = J(1000, 1, 1), st_data(., ("x3", "w3"))
u = st_data(., "u")
e = ols(X2, u)
xu = X2'u/1000
st_matrix("E", (e', xu', 1/det(X2'X2)))
end
pnum sec2_3_multicol err1 E[1,1] err2 E[1,2] err3 E[1,3] mean_u mu cov_xu cxu cov_wu cwu xu1 E[1,4] xu2 E[1,5] xu3 E[1,6] inv_det E[1,7]

* 2.4 returns to schooling
import delimited "$adm/nls.csv", asdouble clear
destring lwage76 wage76, replace force
keep if !missing(lwage76)
gen double exp = age76 - ed76 - 6
gen double exp2 = exp^2/100
regress lwage76 ed76
pex sec2_4_lm1
regress lwage76 ed76 exp exp2
pex sec2_4_lm2
regress lwage76 ed76 exp exp2 black reg76r
pex sec2_4_lm3
regress lwage76 ed76 exp exp2 black reg76r smsa76r smsa66r reg662 reg663 reg664 reg665 reg666 reg667 reg668 reg669
pex sec2_4_lm4

* 2.5 dual path model
import delimited "$adm/sim/ch02_dual.csv", asdouble clear
gen double w = rw + 4*x
gen double y = 1 + 3*w + u
regress y x
scalar e_hat = _b[x]
regress y w
scalar c_hat = _b[w]
regress w x
pnum sec2_5_dual b_hat e_hat-c_hat*_b[x]

import delimited "$adm/sim/ch02_rep_x.csv", asdouble clear
mata: MX = st_data(., .)
import delimited "$adm/sim/ch02_rep_w.csv", asdouble clear
mata: MW = st_data(., .)
import delimited "$adm/sim/ch02_rep_u.csv", asdouble clear
mata: MU = st_data(., .)
mata:
R = cols(MX); n = rows(MX); one = J(n, 1, 1)
B = J(R, 3, .)
for (r = 1; r <= R; r++) {
    x = MX[., r]; w = MW[., r] + 4*x; y = 1 :+ 3*w + MU[., r]
    Z = one, x, w
    b = ols(Z, y)
    e = y - Z*b
    V = (e'e/(n - 3))*invsym(Z'Z)
    B[r, .] = (b[2], b[2]/sqrt(V[2, 2]), ols((one, x), y)[2] - ols((one, x), w)[2]*ols((one, w), y)[2])
}
st_matrix("S", (mean(B), sqrt(diagonal(variance(B)))'))
st_matrix("D", dual((one, x), (one, w), y)')
end
pnum sec2_5_rep mean_std S[1,1] mean_t S[1,2] mean_dual S[1,3] sd_std S[1,4] sd_t S[1,5] sd_dual S[1,6]
pnum sec2_5_matrix icpt D[1,1] x D[1,2]

* 2.6 Boston HMDA data
import delimited "$adm/hmda_aer.csv", asdouble clear stringcols(_all)
gen double married = s23a == "M" if s23a != "NA"
drop s23a s19a s49 s54
destring _all, replace force
gen double deny = cond(s7 == 3, 1, cond(inlist(s7, 1, 2), 0, .))
gen double black = s13 == 3 if !missing(s13)
gen double lwage = log(s31a) if s31a > 0 & s31a < 999999
gen double mhist = s42
gen double chist = s43
gen double phist = s44
gen double emp = s25a
replace emp = . if emp > 1000
local small lwage chist mhist phist emp

mata:
void dual_data(string scalar cols, real matrix X, real matrix W, real colvector y)
{
    real matrix Z
    Z = st_data(., ("deny", "black", tokens(cols)))
    Z = select(Z, rowmissing(Z) :== 0)
    y = Z[., 1]
    X = J(rows(Z), 1, 1), Z[., 2]
    W = J(rows(Z), 1, 1), Z[., 3..cols(Z)]
}
dual_data(st_local("small"), X2 = ., W2 = ., Y2 = .)
st_matrix("D", (dual(X2, W2, Y2)', rows(Y2)))
end
pnum sec2_6_direct icpt D[1,1] black D[1,2] n D[1,3]

gen double dr = s45 if !(s45 > 999999)
gen double clines = s41 if !(s41 > 999999)
gen double male = s15 == 1 if !missing(s15)
gen double suff = s11 if !(s11 > 999999)
gen double assets = s35 if !(s35 > 999999)
foreach v in s6 s50 s33 school s57 s48 s39 chval s20 {
    replace `v' = . if `v' > 999999
}
gen double lr = s6/s50
gen double pr = s33/s50
gen double coap = s16 == 4 if !missing(s16)
gen double lwage_coap = log(s31c) if s31c > 0 & s31c < 999999
gen double lwage_coap2 = cond(coap == 1, lwage_coap, 0) if !missing(coap)
gen double emp_sq = emp^2
gen double lr_sq = lr^2
gen double pr_sq = pr^2
gen double clines_sq = clines^2
local large lwage chist mhist phist emp emp_sq married dr clines male suff assets lr pr coap s20 s24a s27a s39 s48 s53 s55 s56 s57 chval school bd mi old vr uria netw dnotown dprop lwage_coap2 lr_sq pr_sq clines_sq rtdum
mata:
dual_data(st_local("large"), X2 = ., W2 = ., Y2 = .)
st_matrix("D", (dual(X2, W2, Y2)', rows(Y2)))
end
pnum sec2_6_direct_large icpt D[1,1] black D[1,2] n D[1,3]

preserve
import delimited "$adm/sim/ch02_bs.csv", asdouble clear
mata: IB = st_data(., .)
restore
mata:
K = cols(IB)
B = J(K, 2, .)
for (k = 1; k <= K; k++) {
    i = IB[., k]
    B[k, .] = dual(X2[i, .], W2[i, .], Y2[i])'
}
T = J(2, 4, .)
for (j = 1; j <= 2; j++) T[j, .] = (mean(B[., j]), sqrt(variance(B[., j])), rq7(B[., j], .025), rq7(B[., j], .975))
st_matrix("T", T)
end
pnum sec2_6_bootstrap est_0 T[1,1] sd_0 T[1,2] lo_0 T[1,3] hi_0 T[1,4] est_1 T[2,1] sd_1 T[2,2] lo_1 T[2,3] hi_1 T[2,4]

parity_close
