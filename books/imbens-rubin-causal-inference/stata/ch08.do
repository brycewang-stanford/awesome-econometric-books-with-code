* Imbens and Rubin, chapter 8 -- Stata reference run for ch08_model_based.py
clear all
do ir_setup.do
parity_open ch08

ir_nsw
generate double re74pos = 1 - u74
generate double re75pos = 1 - u75
local X age education married nodegree black re74 re74pos re75 re75pos
regress re78 `X' if treat == 1
pex ex8_1_ols_treated
predict double yhat1
regress re78 `X' if treat == 0
pex ex8_2_ols_control
predict double yhat0
generate double y1 = cond(treat == 1, re78, yhat1)
generate double y0 = cond(treat == 0, re78, yhat0)
generate double tau = y1 - y0
quietly summarize tau
local all = r(mean)
quietly summarize tau if treat == 1
local tt = r(mean)
quietly summarize tau if treat == 0
pnum ex8_3_impute tau_fs `all' tau_t `tt' tau_c r(mean)

parity_close
