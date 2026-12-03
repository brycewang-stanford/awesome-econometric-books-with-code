* Facure, Causal Inference in Python, Chapter 6 -- Effect Heterogeneity
* (ch06.do). Reads the benchmark scores written by ch06_effect_heterogeneity.py.
clear all
do cip_setup.do
parity_open ch06

cipcsv daily_restaurant_sales.csv
gen byte hol = is_holiday == "True"
local rhs i.month i.weekday i.hol c.discounts c.discounts#i.month c.discounts#i.weekday ///
    c.discounts#i.hol competitors_price c.discounts#c.competitors_price
regress sales `rhs'
pex ex6_1
predict double p0
replace discounts = discounts + 1
predict double p1
replace discounts = discounts - 1
gen double ols_cate = p1 - p0
quietly summarize ols_cate
pnum ex6_2 mean r(mean) min r(min) max r(max)
drop p0 p1

gen byte test = day >= "2018-01-01"
regress sales `rhs' if !test
pex ex6_3
predict double p0
replace discounts = discounts + 1
predict double p1
replace discounts = discounts - 1
gen double cate_pred = round(p1 - p0, 1e-8)   // same ties as Python's np.round(, 8)
keep if test
preserve
cipcsv ch06_scores.csv sim
tempfile scores
save `scores'
restore
merge 1:1 rest_id day using `scores', nogenerate

regress sales discounts
pex ex6_4
local all = _b[discounts]
gaincurve ex6_5 sales discounts cate_pred
gaincurve ex6_6 sales discounts ml_pred
gaincurve ex6_7 sales discounts rand_m_pred

quietly regress sales i.month i.weekday i.hol competitors_price
predict double y_res, resid
quietly regress discounts i.month i.weekday i.hol competitors_price
predict double t_res, resid
gen double tau_hat = y_res/t_res
gen double w = t_res^2
local out
foreach m in rand_m_pred ml_pred cate_pred {
    gen double se_`m' = (tau_hat - `m')^2
    quietly summarize se_`m' [aweight = w]
    local out `out' `m' `r(mean)'
}
pnum ex6_8 `out'

parity_close
