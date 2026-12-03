* Hanck, Arnold, Gerber and Schmelzer, Introduction to Econometrics with R,
* Chapter 2 -- probability theory (ch02.do). Distribution functions are
* Stata's, the integrals use Mata's Quadrature(), the simulated draws are the
* ones ch02_probability_theory.py writes to $hk/sim (run it first).
clear all
do hk_setup.do
parity_open ch02

* 2.1 a die: mean(1:6), var(1:6)
clear
set obs 6
gen double d = _n
psum sec2_1_die d

* 2.1 Bernoulli trials
local args p5 binomialp(10,5,0.5) p4to7 binomial(10,7,0.5)-binomial(10,3,0.5) p4to7_cdf binomial(10,7,0.5)-binomial(10,3,0.5)
forvalues j = 0/10 {
    local args `args' pdf`j' binomialp(10,`j',0.5)
}
forvalues j = 0/10 {
    local args `args' cdf`j' binomial(10,`j',0.5)
}
pnum sec2_1_binom `args'

import delimited "$hk/sim/ch02_rolls.csv", asdouble clear
psum sec2_1_rolls roll

* 2.1 continuous: f(x) = 3/x^4
mata:
real scalar f1(real scalar z) return(3/z^4)
real scalar f2(real scalar z) return(z*3/z^4)
real scalar f3(real scalar z) return(z^2*3/z^4)
real scalar phi(real scalar z) return(1/sqrt(2*pi())*exp(-0.5*z^2))
q = Quadrature(); q.setEvaluator(&f1()); q.setLimits((1, .)); st_numscalar("I1", q.integrate())
q = Quadrature(); q.setEvaluator(&f2()); q.setLimits((1, .)); st_numscalar("I2", q.integrate())
q = Quadrature(); q.setEvaluator(&f3()); q.setLimits((1, .)); st_numscalar("I3", q.integrate())
q = Quadrature(); q.setEvaluator(&phi()); q.setLimits((., 1.337)); st_numscalar("IN", q.integrate())
end
pnum sec2_1_cont area I1 EX I2 VarX I3-I2^2

pnum sec2_1_normal d_m196 normalden(-1.96) d_0 normalden(0) d_196 normalden(1.96) int_1337 IN p_1337 normal(1.337) p_within196 1-2*normal(-1.96) p_3to4 normal((4-5)/5)-normal((3-5)/5)
pnum sec2_1_F p Ftail(3,14,2)

* 2.2 two dice
clear
set obs 11
gen double S = _n + 1
gen double PS = cond(S <= 7, S - 1, 13 - S)/36
gen double SP = S*PS
quietly summarize SP
scalar ES = r(sum)
gen double V = (S - ES)^2*PS
quietly summarize V
pnum sec2_2_dice ES ES VarS r(sum)

import delimited "$hk/sim/ch02_avgs.csv", asdouble clear
psum sec2_2_avgs avg
import delimited "$hk/sim/ch02_chisq.csv", asdouble clear
psum sec2_2_chisq x
import delimited "$hk/sim/ch02_coins.csv", asdouble clear
psum sec2_2_lln y
import delimited "$hk/sim/ch02_clt.csv", asdouble clear
psum sec2_2_clt z5 z20 z75 z100

parity_close
