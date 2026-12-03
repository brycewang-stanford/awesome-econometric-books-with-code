* Barrett, D'Agostino McGowan and Gerke, Causal Inference in R, Chapter 14 --
* interaction (ch14.do).
clear all
do cir_setup.do
parity_open ch14

sd 9
local t park_extra_magic_morning
regress wait_minutes_posted_avg i.`t'##(c.regular c.value) park_close park_temperature_high
margins, dydx(`t')
pmg ex14_1 1
margins if `t' == 1, dydx(`t')
pmg ex14_1 2
margins if `t' == 0, dydx(`t')
pmg ex14_1 3

logit `t' regular value park_close park_temperature_high
predict double ps, pr
gen double w_ate = cond(`t', 1/ps, 1/(1 - ps))
gen double w_att = cond(`t', 1, ps/(1 - ps))
gen double w_atc = cond(`t', (1 - ps)/ps, 1)
regress wait_minutes_posted_avg `t' [aweight = w_ate]
pex ex14_2
regress wait_minutes_posted_avg `t' [aweight = w_att]
pex ex14_3
regress wait_minutes_posted_avg `t' [aweight = w_atc]
pex ex14_4

parity_close
