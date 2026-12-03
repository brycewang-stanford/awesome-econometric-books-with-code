* Ruppert & Matteson, SDAFE 2e, Chapter 19 (ch19.do).
clear all
do sd_setup.do
parity_open ch19

import delimited using "$csv/SP500.csv", clear asdouble case(preserve)
keep in 1784/2783
gen t = _n
tsset t
* R's quantile type 7: x[floor(h)] + (h - floor(h)) (x[floor(h)+1] - x[floor(h)]), h = (n - 1) alpha + 1
preserve
sort r500
local h = (_N-1)*.05 + 1
local lo = floor(`h')
scalar q = r500[`lo'] + (`h'-`lo')*(r500[`lo'+1] - r500[`lo'])
restore
quietly count if r500 < scalar(q)
local nb = r(N)
quietly summarize r500 if r500 < scalar(q)
local es = -20000*r(sum)/`nb'
quietly summarize r500
pnum ex19_1_var q scalar(q) VaR_nonp -20000*scalar(q) n_below `nb' ES_nonp `es' VaR_norm -20000*(r(mean)+r(sd)*invnormal(.05))
quietly arch r500, arch(1) garch(1) distribution(t) $tight
parch ex19_2_garch_t

parity_close
