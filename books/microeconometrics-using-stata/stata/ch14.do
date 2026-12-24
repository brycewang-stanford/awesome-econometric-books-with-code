* Microeconometrics Using Stata (2nd ed.), Chapter 14: flexible regression --
* Stata reference run of mus214flexreg.do. The finite mixtures use the MABEL
* data; the semiparametric examples use data drawn by mus_data.py. The random
* draws of 14.2, npregress, fp, orthpoly and gam are left out.
clear all
do mus_setup.do
parity_open ch14

* 14.2  Finite mixtures: log earnings of Australian doctors
use "$mus/mus214mabelfmm", clear
global xlist logyhrs female childu5 expr exprsq pgradoth pracsize
psum sec14_2_summ logyearn $xlist
regress logyearn $xlist, vce(robust)
pex sec14_2_ols
predict double uhat, resid
psum sec14_2_uhat uhat
fmm 2, nolog vce(robust): regress logyearn $xlist
pnz sec14_2_fmm2
psc sec14_2_ll2 e(ll)
estat lcmean
matrix b = r(b)
psc sec14_2_lcmean1 b[1,1]
psc sec14_2_lcmean2 b[1,2]
estat lcprob
matrix b = r(b)
matrix V = r(V)
psc sec14_2_lcprob1 b[1,1]
psc sec14_2_lcprob1_se sqrt(V[1,1])
predict double postprob*, classposteriorpr
psum sec14_2_post postprob1
margins, dydx(female)
pmg sec14_2_margins_female
test (_b[logyearn:1.Class#c.logyhrs] = _b[logyearn:2.Class#c.logyhrs])
psc sec14_2_test1 r(chi2)
test (_b[logyearn:1.Class#c.female] = _b[logyearn:2.Class#c.female]) ///
    (_b[logyearn:1.Class#c.childu5] = _b[logyearn:2.Class#c.childu5])
psc sec14_2_test2 r(chi2)
qui fmm 1, vce(robust): regress logyearn $xlist
estat ic
matrix S = r(S)
psc sec14_2_fmm1_ll S[1,3]
psc sec14_2_fmm1_aic S[1,5]
psc sec14_2_fmm1_bic S[1,6]
qui fmm 3, vce(robust): regress logyearn $xlist
estat ic
matrix S = r(S)
psc sec14_2_fmm3_ll S[1,3]
psc sec14_2_fmm3_bic S[1,6]
* The reference is not the book's default run. The book's command
*   fmm 2, lcprob(female) lcbase(2) vce(robust): regress logyearn logyhrs expr exprsq pgradoth pracsize
* stops at a local maximum (log likelihood -4014.12); random starting values reach
* a higher one (-3973.46)
qui fmm 2, lcprob(female) lcbase(2) nolog vce(robust) startvalues(randomid, draws(10) seed(1)) ///
    emopts(iterate(100)): regress logyearn logyhrs expr exprsq pgradoth pracsize
psc sec14_2_lcprob_ll e(ll)
psc sec14_2_lcprob_ll_default e(ll)
pnz sec14_2_fmm_lcprob

* 14.3-14.5  Semiparametric regression: y = 1 + x1 + x2 + z + z^2 + 2 e
import delimited using "$mus/sim_ch14_semi.csv", clear asdouble
generate double x1 = n1
generate double x2 = n2 + 0.5*x1
generate double z = n3 + 0.5*x1
generate double zsq = z^2
generate double y = 1 + x1 + x2 + z + zsq + 2*e
psum sec14_3_summ y x1 x2 z
regress y x1 x2 z zsq
pex sec14_3_true
regress y c.z##c.z##c.z##c.z, vce(robust)
pex sec14_3_quartic
generate double zseg1 = z
generate double zseg2 = cond(z > -1, z + 1, 0)
generate double zseg3 = cond(z > 1, z - 1, 0)
regress y zseg1 zseg2 zseg3, vce(robust)
pex sec14_4_piecewise
mkspline zmk1 -1 zmk2 1 zmk3 = z, marginal
regress y zmk1 zmk2 zmk3, vce(robust)
pex sec14_4_mkspline
regress y x1 x2 zmk1 zmk2 zmk3, vce(robust)
pex sec14_4_partial
mkspline zspline = z, cubic nknots(5) displayknots
matrix k = r(knots)
forvalues j = 1/5 {
    psc sec14_4_knot`j' k[1,`j']
}
regress y zspline*, vce(robust)
pex sec14_4_natural
predict double yhatnatural, xb
psum sec14_4_yhatnat yhatnatural
lpoly y z, degree(1) at(z) generate(yhatlpoly) kernel(epan2) nograph
psc sec14_5_bwidth r(bwidth)
psum sec14_5_lpoly yhatlpoly
lowess y z, generate(yhatlowess) nograph
psum sec14_5_lowess yhatlowess

parity_close
