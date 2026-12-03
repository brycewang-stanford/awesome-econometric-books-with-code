* Facure, Chapter 17 -- Predictive Models 101 (ch17.do).
* Reads the train/test split written by ch17_predictive_models.py.
clear all
do fb_setup.do
parity_open ch17

fbcsv ch17_split.csv sim
tempfile split
save `split'
fbcsv customer_features.csv
tempfile feat
save `feat'
fbcsv customer_transactions.csv
egen double net_value = rowtotal(cacq day_*)
keep customer_id net_value
merge 1:1 customer_id using `feat', keep(match) nogenerate
merge 1:1 customer_id using `split', keep(match) nogenerate

quietly summarize net_value if train == 1
pnum ex17_1 mean_train r(mean)

levelsof region if train == 1, local(regions)
local invest
local nreg = 0
foreach r of local regions {
    quietly mean net_value if train == 1 & region == `r'
    file write pfile "ex17_2,r`r'," %21.0g (_b[net_value]) "," %21.0g (_se[net_value]) _n
    if _b[net_value] - 1.96*_se[net_value] > 0 {
        local invest `invest' `r'
        local ++nreg
    }
}
gen byte invest = 0
foreach r of local invest {
    replace invest = 1 if region == `r'
}
quietly summarize net_value if train == 0 & invest == 1
local s = r(sum)
quietly count if train == 0
pnum ex17_3 n_regions `nreg' region_policy_gain `s'/r(N)

parity_close
