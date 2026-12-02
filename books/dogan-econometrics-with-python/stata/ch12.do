* Dogan and Taspinar, Introduction to Econometrics with Python, Chapter 12 --
* review of probability (ch12.do). Distribution functions are Stata's; the
* integrals use Mata's Quadrature(); the simulated draws are the ones the
* Python script writes to $dg/sim (run ch12_probability.py first).
clear all
do dg_setup.do
parity_open ch12

* Table 12.1: the number of connection failures M
clear
input m p
0 0.80
1 0.10
2 0.06
3 0.03
4 0.01
end
gen F = sum(p)
gen mp = m*p
quietly summarize mp
scalar EM = r(sum)
gen v = (m - EM)^2*p
quietly summarize v
scalar VM = r(sum)
pnum sec12_1_M P12 p[2]+p[3] F0 F[1] F1 F[2] F2 F[3] F3 F[4] F4 F[5] mean EM var VM sd sqrt(VM)

* Examples 12.12 and 12.15: integrals with Mata
mata:
real scalar f1(real scalar z) return(3/z^4)
real scalar f2(real scalar z) return(z*3/z^4)
q = Quadrature(); q.setEvaluator(&f1()); q.setLimits((1, .)); st_numscalar("I1", q.integrate())
q = Quadrature(); q.setEvaluator(&f2()); q.setLimits((1, .)); st_numscalar("I2", q.integrate())
end
pnum sec12_2_quad integral I1 EY I2

* Example 12.18: Bernoulli(0.7), analytic and the 1,000 draws
local pb 0.7
pnum sec12_3_bernoulli skewness `pb'*(1-`pb')*(1-2*`pb')/(`pb'*(1-`pb'))^1.5 kurtosis ((-`pb')^4*(1-`pb')+(1-`pb')^4*`pb')/(`pb'*(1-`pb'))^2
import delimited "$dg/sim/ch12_bernoulli.csv", asdouble clear
quietly summarize g, detail
pnum sec12_3_draws mean r(mean) sd r(sd) skewness r(skewness) kurtosis r(kurtosis)

* Example 12.19: the median, in closed form
psc sec12_4_median 4.5/0.5^(1/3) - 4.5

* Table 12.2: weather and commuting times
scalar J00 = 0.15
scalar J01 = 0.07
scalar J10 = 0.15
scalar J11 = 0.63
scalar PX0 = J00 + J10
scalar PX1 = J01 + J11
scalar PY0 = J00 + J01
scalar PY1 = J10 + J11
scalar EYX1 = J11/PX1
scalar VYX1 = (1 - EYX1)^2*J11/PX1 + (0 - EYX1)^2*J01/PX1
scalar COV = J11 - PX1*PY1
pnum sec12_5_joint PX0 PX0 PY0 PY0 F01 J00+J10 PY1_X0 J10/PX0 PX1_Y1 J11/PY1 EY_X1 EYX1 VY_X1 VYX1 cov COV corr COV/sqrt(PX1*(1-PX1)*PY1*(1-PY1))

* Example 12.23: F(0.5, 0.5) by nested quadrature
mata:
real scalar inner(real scalar y, real scalar x) return(30*x*y^2)
real scalar outer(real scalar x)
{
    class Quadrature scalar qi
    qi = Quadrature()
    qi.setEvaluator(&inner())
    qi.setArgument(1, x)
    qi.setLimits((x - 1, 0.5))
    return(qi.integrate())
}
q = Quadrature(); q.setEvaluator(&outer()); q.setLimits((0, 0.5)); st_numscalar("F55", q.integrate())
end
psc sec12_6_dblquad F55

* Examples 12.26-12.29
pnum sec12_7_dist normal_interval normal((0.75-0.35)/1.5)-normal((-0.5-0.35)/1.5) z025 invnormal(0.025) z975 invnormal(0.975) chi2_3_5 chi2(3,5) norm_sf2 1-normal(2) t5_sf2 ttail(5,2) F_2_10_3 F(2,10,3)

* Figure 12.20: the law of large numbers
import delimited "$dg/sim/ch12_lln.csv", asdouble clear
foreach n in 2 5 25 100 {
    gen ybar`n' = k`n'/`n'
}
psum sec12_8_lln ybar2 ybar5 ybar25 ybar100

* Figure 12.21: the central limit theorem
import delimited "$dg/sim/ch12_clt.csv", asdouble clear
foreach n in 50 100 500 1000 {
    gen z`n' = sqrt(`n')*(k`n'/`n' - 0.78)/sqrt(0.78*(1 - 0.78))
}
psum sec12_9_clt z50 z100 z500 z1000

parity_close
