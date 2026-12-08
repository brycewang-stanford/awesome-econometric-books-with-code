* Rosenbaum, Design of Observational Studies, Chapter 3 (sensitivity for pairs).
* Needs rbounds (SSC).
clear all
do dos_setup.do
parity_open ch03

import delimited using "$csv/werfel.csv", clear asdouble
gen double d = serpc_p - cerpc_p
rbounds d, gamma(3)
prb ex3_5_senwilcox

* amplification: Delta = (Gamma*Lambda - 1)/(Lambda - Gamma)
pnum ex3_6_amplify lam5 (3*5-1)/(5-3) lam58 (3*5.8-1)/(5.8-3) lam7 (3*7-1)/(7-3)

signrank d = 0
psc ex3_5_g1_signrank r(z)
rbounds d, gamma(1)
prb ex3_5_g1_hl

import delimited using "$csv/lead.csv", clear asdouble
rbounds dif, gamma(1 2)
prb ex3_43_lead
matrix M = r(outmat)
* two-sided: twice the smaller one-sided bound
pnum ex3_43_lead_p2 g1 2*M[1,2] g2 2*M[2,2]
parity_close
