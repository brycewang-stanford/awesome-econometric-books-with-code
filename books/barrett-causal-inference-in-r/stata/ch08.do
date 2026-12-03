* Barrett, D'Agostino McGowan and Gerke, Causal Inference in R, Chapter 8 --
* propensity score models (ch08.do). nnround.ado is MatchIt's greedy matching (psmatch2,
* noreplacement takes one neighbour only and stores the score in float).
clear all
do cir_setup.do
parity_open ch08

sd 9
logit park_extra_magic_morning regular value park_close park_temperature_high
pex ex8_1
predict double ps, pr
lroc, nograph
pnum ex8_2 auc r(area)

quietly summarize ps if park_extra_magic_morning == 0
local min0 = r(min)
local max0 = r(max)
quietly summarize ps if park_extra_magic_morning == 1
local min1 = r(min)
local max1 = r(max)
quietly count if park_extra_magic_morning == 0 & ps < `min1'
local below = r(N)
quietly count if park_extra_magic_morning == 1 & ps > `max0'
local above = r(N)
quietly count if park_extra_magic_morning == 0 & ps <= 0.1
local low0 = r(N)
quietly count if park_extra_magic_morning == 1 & ps <= 0.1
pnum ex8_3 min0 `min0' max0 `max0' min1 `min1' max1 `max1' unexp_below `below' ///
    exp_above `above' low0 `low0' low1 `r(N)'

* matching on the logit of the score
gen double lps = logit(ps)
nnround park_extra_magic_morning lps, ratio(1) generate(m1)
quietly count if m1 == 1 & park_extra_magic_morning == 1
local nt = r(N)
quietly summarize ps if m1 == 1 & park_extra_magic_morning == 0
pnum ex8_4 treated `nt' controls r(N) ps_sum r(sum)
nnround park_extra_magic_morning lps, ratio(4) generate(m4)
quietly count if m4 == 1 & park_extra_magic_morning == 1
local nt = r(N)
quietly summarize ps if m4 == 1 & park_extra_magic_morning == 0
pnum ex8_5 treated `nt' controls r(N) ps_sum r(sum)
quietly summarize lps
nnround park_extra_magic_morning lps, ratio(2) caliper(`=0.2*r(sd)') generate(m2)
quietly count if m2 == 1 & park_extra_magic_morning == 1
local nt = r(N)
quietly summarize ps if m2 == 1 & park_extra_magic_morning == 0
pnum ex8_6 treated `nt' controls r(N) ps_sum r(sum)

* weights
gen double w = cond(park_extra_magic_morning, 1/ps, 1/(1 - ps))
quietly count if w > 10
local over = r(N)
quietly summarize w
pnum ex8_7 mean r(mean) min r(min) max r(max) sum r(sum) over10 `over' ///
    w1 w[1] w2 w[2] w3 w[3] w4 w[4] w5 w[5] w6 w[6]
quietly summarize park_extra_magic_morning
local p = r(mean)
gen double sw = cond(park_extra_magic_morning, `p'/ps, (1 - `p')/(1 - ps))
quietly summarize sw
pnum ex8_8 mean r(mean) min r(min) max r(max) n r(N) sum r(sum)

* adaptive trimming, refit; truncation at the first percentile
crump ps
gen byte keep = min(ps, 1 - ps) >= r(alpha)
quietly count if !keep
pnum ex8_9 trimmed r(N)
logit park_extra_magic_morning regular value park_close park_temperature_high if keep
pex ex8_10
q7 ps, p(0.01)
local lower = r(q)
quietly count if ps < `lower'
local nt = r(N)
gen double pst = max(ps, `lower')
gen double tw = cond(park_extra_magic_morning, `p'/pst, (1 - `p')/(1 - pst))
quietly summarize tw
pnum ex8_11 lower `lower' truncated `nt' mean r(mean) min r(min) max r(max) sum r(sum)

parity_close
