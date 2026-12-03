* Chernozhukov et al., Applied Causal Inference Powered by ML and AI --
* module CM2 (ch07.do). Run ch07_collider_bias.py first: it writes the draws.
clear all
do cml_setup.do
parity_open ch07

import delimited using "$sim/ch07_hollywood.csv", clear asdouble
regress talent beauty
pex sec7_1_ols
regress talent beauty congeniality
pex sec7_1_ols_collider
regress talent beauty if congeniality > 0
pex sec7_1_ols_selected

parity_close
