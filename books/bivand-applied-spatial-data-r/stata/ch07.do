* Bivand, Pebesma and Gomez-Rubio, Chapter 7 -- the logistic regressions of
* the asthma case-control data (ch07.do). Reads spasthma.csv, which
* ch07_point_patterns.py writes to $asdar.
clear all
do asdar_setup.do
parity_open ch07

import delimited using "$asdar/spasthma.csv", clear asdouble case(preserve)

* glm(y ~ HayFeverf, family = "binomial") (sppa.R:1226)
logit y hayfever
pex ex7_1_glm

* the parametric part of the book's GAM, children with Gender 1 or 2 (not in the book)
logit y dist1 dist2 dist3 droads gender2 Age hayfever smoking if inlist(Gender, 1, 2)
pex ex7_2b_glm_param

parity_close
