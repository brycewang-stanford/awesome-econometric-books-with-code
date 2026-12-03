* Heiss and Brunner, Using Python for Introductory Econometrics, Chapter 2 --
* Stata reference run (ch02.do). Run ch02_simple_regression.py first: it
* saves the simulation draws that this file reads.
clear all
do hp_setup.do
parity_open ch02

use "$hd/ceosal1.dta", clear
quietly correlate roe salary, covariance
local b1 = r(cov_12)/r(Var_1)
quietly summarize salary
local ybar = r(mean)
quietly summarize roe
pnum ex2_3_manual b1 `b1' b0 `ybar'-`b1'*r(mean)
regress salary roe
pex ex2_3
predict double salary_hat, xb
predict double u_hat, residuals
local terms
forvalues i = 1/15 {
    local terms `terms' salary_hat`i' salary_hat[`i']
}
forvalues i = 1/15 {
    local terms `terms' u_hat`i' u_hat[`i']
}
pnum ex2_6 `terms'
local r2 = e(r2)
quietly summarize salary
local vy = r(Var)
quietly summarize salary_hat
local vyh = r(Var)
quietly summarize u_hat
local vu = r(Var)
quietly correlate salary salary_hat
pnum ex2_8 R2_a `vyh'/`vy' R2_b 1-`vu'/`vy' R2_c r(rho)^2 R2 `r2'
regress salary roe
pex sec2_1_full
regress salary roe, noconstant
pex sec2_1_origin
regress salary
pex sec2_1_const
quietly summarize salary
psc sec2_1_sal_mean r(mean)
generate double ln_salary = log(salary)
generate double ln_sales = log(sales)
regress ln_salary ln_sales
pex ex2_11

use "$hd/wage1.dta", clear
regress wage educ
pex ex2_4
local b0 = _b[_cons]
local b1 = _b[educ]
quietly summarize educ
local xb = `b0' + `b1'*r(mean)
quietly summarize wage
pnum ex2_7 wage_pred `xb' wage_mean r(mean)
generate double ln_wage = log(wage)
regress ln_wage educ
pex ex2_10

use "$hd/vote1.dta", clear
regress voteA shareA
pex ex2_5
regress voteA shareA
pex ex2_9

use "$hd/meap93.dta", clear
regress math10 lnchprg
pex ex2_12
local SER = e(rmse)
local n = e(N)
generate double l2 = lnchprg^2
quietly summarize l2
local m2 = r(mean)
quietly summarize lnchprg
local sdx = r(sd)
pnum ex2_12_manual SER `SER' b1_se `SER'/(`sdx'*sqrt(`n'-1))*sqrt(`m2') b0_se `SER'/(`sdx'*sqrt(`n'-1))

* ---- simulations on the draws of ch02_simple_regression.py ----
mata:
// row-wise OLS of Y on X (X: same shape as Y, or one row used for all rows)
real matrix slr(real matrix Y, real matrix X)
{
    real matrix Xf, Xd
    real colvector xm, ym, b1
    Xf = (rows(X) == 1 ? J(rows(Y), 1, X) : X)
    xm = rowsum(Xf) :/ cols(Xf)
    ym = rowsum(Y) :/ cols(Y)
    Xd = Xf :- xm
    b1 = rowsum(Xd :* Y) :/ rowsum(Xd :^ 2)
    return((ym - b1 :* xm, b1))
}
void post4(string scalar id, real matrix B)
{
    st_numscalar("m0", mean(B[., 1])); st_numscalar("m1", mean(B[., 2]))
    st_numscalar("v0", variance(B[., 1])); st_numscalar("v1", variance(B[., 2]))
    stata("pnum " + id + " b0_mean m0 b1_mean m1 b0_var v0 b1_var v1")
}
S = hp_draws("ch02_sample", 2, 1000)
st_matrix("S", S')
M = hp_draws("ch02_model", 10000, 2000)
post4("sec2_3_sim_model", slr(1 :+ 0.5 :* M[., 1..1000] + M[., 1001..2000], M[., 1..1000]))
x = hp_draws("ch02_condx", 1, 1000)
post4("sec2_4_sim_condx", slr(1 :+ 0.5 :* x :+ hp_draws("ch02_condx", 10000, 1000, 1000), x))
x = hp_draws("ch02_viol4", 1, 1000)
post4("sec2_5_sim_viol4", slr(1 :+ 0.5 :* x :+ hp_draws("ch02_viol4", 10000, 1000, 1000), x))
x = hp_draws("ch02_viol5", 1, 1000)
post4("sec2_6_sim_viol5", slr(1 :+ 0.5 :* x :+ hp_draws("ch02_viol5", 10000, 1000, 1000), x))
xc = hp_draws("ch02_tests", 1, 10)
T = hp_draws("ch02_tests", 10000, 20, 10)
Buc = slr(1 :+ 2 :* T[., 1..10] + T[., 11..20], T[., 1..10])
Bc = slr(1 :+ 2 :* xc :+ T[., 11..20], xc)
st_numscalar("a1", mean(Buc[., 1])); st_numscalar("a2", mean(Bc[., 1]))
st_numscalar("a3", mean(Buc[., 2])); st_numscalar("a4", mean(Bc[., 2]))
st_numscalar("a5", variance(Buc[., 1])); st_numscalar("a6", variance(Bc[., 1]))
st_numscalar("a7", variance(Buc[., 2])); st_numscalar("a8", variance(Bc[., 2]))
end
pnum sec2_7_sim_tests b0_uc_mean a1 b0_c_mean a2 b1_uc_mean a3 b1_c_mean a4 b0_uc_var a5 b0_c_var a6 b1_uc_var a7 b1_c_var a8

clear
svmat double S, names(col)
rename (c1 c2) (x u)
generate double y = 1 + 0.5*x + u
regress y x
pex sec2_2_sim_sample
generate double x2 = x^2
quietly summarize x2
local m = r(mean)
quietly summarize x
pnum sec2_2_sim_moments x_sq_mean `m' x_var r(Var)*(r(N)-1)

parity_close
