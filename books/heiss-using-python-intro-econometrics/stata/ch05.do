* Heiss and Brunner, Using Python for Introductory Econometrics, Chapter 5 --
* Stata reference run (ch05.do). Run ch05_asymptotics.py first: it saves
* the simulation draws that this file reads.
clear all
do hp_setup.do
parity_open ch05

mata:
void simslope(string scalar kind, string scalar id)
{
    real matrix X, U, Y, Xd
    real colvector b1
    X = hp_draws("ch05_" + kind, 10000, 100)
    U = hp_draws("ch05_" + kind, 10000, 100, 1000000)
    Y = 1 :+ 0.5 :* X + U
    Xd = X :- rowsum(X) :/ 100
    b1 = rowsum(Xd :* Y) :/ rowsum(Xd :^ 2)
    st_numscalar("m", mean(b1)); st_numscalar("v", variance(b1))
    stata("pnum " + id + " b1_mean m b1_var v")
}
simslope("norm", "sec5_1_sim_norm")
simslope("chisq", "sec5_2_sim_chisq")
simslope("uncond", "sec5_3_sim_uncond")
simslope("unif", "sec5_4_sim_unif")
end

use "$hd/crime1.dta", clear
regress narr86 pcnv ptime86 qemp86
local r2r = e(r2)
predict double utilde, residuals
regress utilde pcnv ptime86 qemp86 avgsen tottime
local LM = e(r2)*e(N)
pnum ex5_3_lm r2_r `r2r' r2_LM e(r2) LM `LM' cv invchi2tail(2,0.10) pval chi2tail(2,`LM')
regress narr86 pcnv ptime86 qemp86 avgsen tottime
pex ex5_3
test avgsen tottime
psc ex5_3_f r(F)
psc ex5_3_fpval r(p)

parity_close
