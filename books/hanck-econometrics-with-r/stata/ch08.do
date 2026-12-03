* Hanck, Arnold, Gerber and Schmelzer, Introduction to Econometrics with R,
* Chapter 8 -- nonlinear regression functions (ch08.do). The artificial
* interaction data are the draws ch08_nonlinear_regression.py writes to
* $hk/sim (run it first).
clear all
do hk_setup.do
parity_open ch08

import delimited "$hk/CASchools.csv", asdouble clear
gen double size = students/teachers
gen double score = (read + math)/2
gen double inc2 = income^2
gen double inc3 = income^3
gen double lninc = ln(income)
gen double lninc2 = lninc^2
gen double lninc3 = lninc^3
gen double lnscore = ln(score)

* 8.1
quietly correlate income score
psc sec8_1_cor r(rho)
regress score income
pex sec8_1_linear
regress score income inc2, vce(robust)
pex sec8_1_quadratic

* 8.2 polynomials
regress score income inc2 inc3
pex sec8_2_cubic
regress score income inc2 inc3, vce(robust)
pex sec8_2_cubic_hc1
test inc2 inc3
psc sec8_2_cubic_F r(F)
psc sec8_2_cubic_F_p r(p)
regress score income inc2
scalar a2 = e(r2_a)
pnum sec8_2_quad_change d10 _b[income]+_b[inc2]*(11^2-10^2) d40 _b[income]+_b[inc2]*(41^2-40^2)
quietly regress score income inc2 inc3
scalar a3 = e(r2_a)

* 8.2 logarithms
regress score lninc, vce(robust)
pex sec8_2_linlog
scalar a4 = e(r2_a)
pnum sec8_2_linlog_change d10 _b[lninc]*(ln(11)-ln(10)) d40 _b[lninc]*(ln(41)-ln(40))
regress lnscore income, vce(robust)
pex sec8_2_loglin
scalar a5 = e(r2_a)
regress lnscore lninc, vce(robust)
pex sec8_2_loglog
scalar a6 = e(r2_a)
regress score lninc lninc2 lninc3, vce(robust)
pex sec8_2_polylog
pnum sec8_2_adj_R2 quadratic a2 cubic a3 LinearLog a4 LogLinear a5 LogLog a6 polyLog e(r2_a)

* 8.3 two binary variables
gen double HiSTR = size >= 20
gen double HiEL = english >= 10
gen double HiSTR_HiEL = HiSTR*HiEL
regress score HiSTR HiEL HiSTR_HiEL, vce(robust)
pex sec8_3_bi
pnum sec8_3_bi_pred S0E0 _b[_cons] S0E1 _b[_cons]+_b[HiEL] S1E0 _b[_cons]+_b[HiSTR] S1E1 _b[_cons]+_b[HiSTR]+_b[HiEL]+_b[HiSTR_HiEL]

* continuous x binary, continuous x continuous
gen double size_HiEL = size*HiEL
regress score size HiEL size_HiEL, vce(robust)
pex sec8_3_bci
gen double size_english = size*english
regress score size english size_english, vce(robust)
pex sec8_3_cci

* 8.4 seven specifications
gen double size2 = size^2
gen double size3 = size^3
gen double HiEL_size2 = HiEL*size2
gen double HiEL_size3 = HiEL*size3
regress score size english lunch, vce(robust)
pex sec8_4_TS1
regress score size english lunch lninc, vce(robust)
pex sec8_4_TS2
regress score size HiEL size_HiEL, vce(robust)
pex sec8_4_TS3
regress score size HiEL size_HiEL lunch lninc, vce(robust)
pex sec8_4_TS4
regress score size size2 size3 HiEL lunch lninc, vce(robust)
pex sec8_4_TS5
regress score size size2 size3 HiEL size_HiEL HiEL_size2 HiEL_size3 lunch lninc, vce(robust)
pex sec8_4_TS6
test size_HiEL HiEL_size2 HiEL_size3
psc sec8_4_TS6_F r(F)
regress score size size2 size3 english lunch lninc, vce(robust)
pex sec8_4_TS7

* 8.3 artificial example
import delimited "$hk/sim/ch08_interactions.csv", asdouble case(preserve) clear
gen double lnY = ln(Y)
gen double XD = X*D
regress lnY X D
pex sec8_3_mod1
regress lnY X D XD
pex sec8_3_mod2
regress lnY X XD
pex sec8_3_mod3

* 8.3 journals
import delimited "$hk/Journals.csv", asdouble clear
gen double lp = ln(price/citations)
gen double lp2 = lp^2
gen double lp3 = lp^3
gen double la = ln(2000 - foundingyear)
gen double la_lp = la*lp
gen double lc = ln(charpp*pages/10^6)
gen double ls = ln(subs)
regress ls lp, vce(robust)
pex sec8_3_J1
regress ls lp la lc, vce(robust)
pex sec8_3_J2
regress ls lp lp2 lp3 la la_lp lc, vce(robust)
pex sec8_3_J3
test lp2 lp3
psc sec8_3_J3_F r(F)
regress ls lp la la_lp lc, vce(robust)
pex sec8_3_J4

parity_close
