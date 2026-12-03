* Facure, Chapter 20 -- Plug-and-Play Estimators (ch20.do).
* Reads the train/test splits written by ch20_plug_and_play_estimators.py.
clear all
do fb_setup.do
parity_open ch20

* binary treatment
fbcsv ch20_email_split.csv sim
tempfile split
save `split'
fbcsv invest_email_rnd.csv
merge 1:1 _n using `split', nogenerate
quietly summarize em1 if train
local ps = r(mean)
gen double ystar = converted*(em1 - `ps')/(`ps'*(1 - `ps')) if train
quietly summarize ystar
local my = r(mean)
regress converted em1 if !train
pnum ex20_1 ps `ps' mean_y_star `my' ate_test _b[em1]
regress ystar age income insurance invested if train
pex ex20_2
predict double cate, xb
preserve
keep if !train
gaincurve ex20_3 converted em1 cate
restore
preserve
keep if train
gaincurve ex20_4 converted em1 cate
restore

* continuous treatment
fbcsv ch20_ice_split.csv sim
save `split', replace
fbcsv ice_cream_sales_rnd.csv
merge 1:1 _n using `split', nogenerate
quietly summarize price if train
local mp = r(mean)
quietly summarize sales if train
gen double ystar = (price - `mp')*(sales - r(mean)) if train
quietly summarize ystar
pnum ex20_5 mean_y_star r(mean)
regress ystar temp weekday cost if train
pex ex20_6
predict double cate, xb
preserve
keep if !train
gaincurve ex20_7 sales price cate
restore
preserve
keep if train
gaincurve ex20_8 sales price cate
restore

parity_close
