* Molak, Causal Inference and Discovery in Python, Chapter 9 (ch09.do).
clear all
do cd_setup.do
parity_open ch09

import delimited using "$sim/ch09_earnings.csv", clear asdouble
* 9.1 naive difference
regress earnings t
pnum ex9_1 diff _b[t]
* 9.2 nearest-neighbour matching on age
teffects nnmatch (earnings age) (t), ate
pest ex9_2 _b[ATE:r1vs0.t] _se[ATE:r1vs0.t]
* 9.3a IPW
teffects ipw (earnings) (t age)
pest ex9_3a _b[ATE:r1vs0.t] _se[ATE:r1vs0.t]

* 9.3b IPW, drug data
import delimited using "$sim/ch09_drug.csv", clear asdouble
teffects ipw (clot) (drug gender)
pest ex9_3b _b[ATE:r1vs0.drug] _se[ATE:r1vs0.drug]

* 9.4 regression adjustment, 9.5 AIPW
import delimited using "$sim/ch09_train.csv", clear asdouble
teffects ra (earnings age python_proficiency) (t)
pest ex9_4 _b[ATE:r1vs0.t] _se[ATE:r1vs0.t]
teffects aipw (earnings age python_proficiency) (t age python_proficiency)
pest ex9_5 _b[ATE:r1vs0.t] _se[ATE:r1vs0.t]

parity_close
