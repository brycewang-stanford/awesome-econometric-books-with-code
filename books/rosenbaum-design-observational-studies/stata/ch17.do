* Rosenbaum, Design of Observational Studies, Chapter 17 and Section 19.2
* (schoket, lead). Needs rbounds (SSC).
clear all
do dos_setup.do
parity_open ch17

import delimited using "$csv/schoket.csv", clear asdouble
gen double d = adductsw - adductsc
rbounds d, gamma(1 1.5)
prb ex17_1_senwilcox
psenu ex19_2_sign d 1 1 1 1 1.5
count if d > 0
local k = r(N)
count if d != 0
pnum ex19_2_sign_exact g1 binomialtail(`r(N)',`k',1/2) g2 binomialtail(`r(N)',`k',1.5/2.5)
psenu ex19_2_u222 d 2 2 2 1 1.5 1.8 2
psenu ex19_2_u555 d 5 5 5 1 1.5 1.8 2
psenu ex19_2_u545 d 5 4 5 1 1.8
psenu ex19_2_u222_exact d 2 2 2 1 1.8, exact
psenu ex19_2_u555_exact d 5 5 5 1 1.8, exact
psenu ex19_2_u545_exact d 5 4 5 1.8, exact

import delimited using "$csv/lead.csv", clear asdouble
rbounds dif, gamma(1 5)
prb ex19_2_lead_senwilcox
psenu ex19_2_lead_u858 dif 8 5 8 5.8
psenu ex19_2_lead_u545 dif 5 4 5 5
psenu ex19_2_lead_u222 dif 2 2 2 5
psenu ex19_2_lead_u858_exact dif 8 5 8 5.8, exact
psenu ex19_2_lead_u545_exact dif 5 4 5 5, exact
psenu ex19_2_lead_u222_exact dif 2 2 2 5, exact
parity_close
