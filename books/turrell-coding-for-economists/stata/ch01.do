* Coding for Economists -- probability and random processes (ch01.do).
clear all
do tc_setup.do
parity_open ch01

* binomial pmf, n = 20, p = 0.3, k = 0..14
matrix P = J(15, 1, .)
forvalues k = 0/14 {
    matrix P[`k'+1, 1] = binomialp(20, `k', 0.3)
}
pmat sec1_1_binom P k

import delimited using "$tc/prob_draws.csv", varnames(1) asdouble clear

* standard normal and N(0.5, 4) draws
quietly summarize vals
scalar m1 = r(mean)
scalar s1 = r(sd)
quietly summarize vals_shift
pnum sec1_2_normal mean m1 sd s1 mean_shift r(mean) sd_shift r(sd)

* die frequencies
matrix F = J(6, 2, .)
forvalues f = 1/6 {
    quietly count if fair == `f'
    matrix F[`f', 1] = r(N)/1000
    quietly count if load == `f'
    matrix F[`f', 2] = r(N)/1000
}
matrix Ff = F[1..6, 1]
matrix Fl = F[1..6, 2]
pmat sec1_3_fair Ff face
pmat sec1_3_loaded Fl face

* normal fitted by maximum likelihood: mean and sd with divisor n
quietly summarize data
pnum sec1_4_fit mean r(mean) sd r(sd)*sqrt((r(N)-1)/r(N))

parity_close
