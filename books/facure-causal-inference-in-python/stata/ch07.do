* Facure, Causal Inference in Python, Chapter 7 -- Meta-Learners (ch07.do).
* Linear base learners throughout (see ch07_meta_learners.py). CATE scores are
* rounded to 1e-8 so that tied scores are the same as in Python.
clear all
do cip_setup.do
parity_open ch07

* ---- T- and X-learner: e-mails, trained on observational data, tested on the RCT
cipcsv email_rnd_data.csv
tempfile rnd
save `rnd'
cipcsv email_obs_data.csv
gen byte train = 1
append using `rnd'
replace train = 0 if missing(train)
quietly ds next_mnth_pv mkt_email train, not
local X `r(varlist)'
local y next_mnth_pv

regress `y' `X' if train & mkt_email == 0
pex ex7_1
predict double mu0
regress `y' `X' if train & mkt_email == 1
pex ex7_2
predict double mu1
gen double tcate = round(mu1 - mu0, 1e-8)
preserve
keep if !train
gaincurve ex7_3 `y' mkt_email tcate
restore

* tight tolerances: Stata's default logit stops ~1e-8 short of the optimum
logit mkt_email `X' if train, tol(1e-12) ltol(1e-14) nrtol(1e-14)
pex ex7_4
predict double ps, pr
gen double w = cond(mkt_email == 1, 1/ps, 1/(1 - ps))
regress `y' `X' [aweight = w] if train & mkt_email == 0
pex ex7_5
predict double mx0
regress `y' `X' [aweight = w] if train & mkt_email == 1
pex ex7_6
predict double mx1
gen double tau = cond(mkt_email == 0, mx1 - `y', `y' - mx0)
regress tau `X' if train & mkt_email == 0
pex ex7_7
predict double mt0
regress tau `X' if train & mkt_email == 1
pex ex7_8
predict double mt1
gen double xcate = round(ps*mt0 + (1 - ps)*mt1, 1e-8)
keep if !train
gaincurve ex7_9 `y' mkt_email xcate

* ---- S-learner: discounts, quadratic and interacted with every covariate
cipcsv discount_data.csv
gen byte hol = is_holiday == "True"
gen byte train = day < "2018-01-01"
local Xc i.month i.weekday i.hol c.competitors_price
local inter
foreach v of local Xc {
    local inter `inter' `v'#c.discounts `v'#c.discounts#c.discounts
}
regress sales `Xc' c.discounts c.discounts#c.discounts `inter' if train
gen double disc = discounts
foreach d in 0 10 20 30 40 {
    quietly replace discounts = `d'
    predict double s`d'
}
replace discounts = disc
* slope of the predictions on the grid: cov(sales_hat, d)/var(d)
gen double scate = round((-20*s0 - 10*s10 + 0*s20 + 10*s30 + 20*s40)/1000, 1e-8)
quietly summarize scate if !train
pnum ex7_10 mean r(mean) sd r(sd) min r(min) max r(max)
preserve
keep if !train
gaincurve ex7_11 sales discounts scate
restore

* ---- R-learner / Double ML: 5 consecutive folds of the training rows
preserve
keep if train
local N = _N
local q = floor(`N'/5)
local r = mod(`N', 5)
gen long i = _n
gen byte fold = .
local start 1
forvalues k = 0/4 {
    local size = `q' + (`k' < `r')
    replace fold = `k' in `start'/`=`start' + `size' - 1'
    local start = `start' + `size'
}
gen double t_res = .
gen double y_res = .
forvalues k = 0/4 {
    foreach v in discounts sales {
        quietly regress `v' `Xc' if fold != `k'
        predict double h, xb
        local r = cond("`v'" == "discounts", "t_res", "y_res")
        quietly replace `r' = `v' - h if fold == `k'
        drop h
    }
}
* sp.dml: the partialling-out estimate with a heteroskedasticity-robust HC0 SE
quietly regress y_res t_res, noconstant vce(robust)
file write pfile "ex7_12,discounts," %21.0g (_b[t_res]) "," %21.0g (_se[t_res]*sqrt((e(N) - 1)/e(N))) _n
regress y_res t_res, noconstant
pex ex7_13
gen double y_star = y_res/t_res
gen double w = t_res^2
regress y_star `Xc' [aweight = w]
pex ex7_14
tempfile rmodel
estimates save `rmodel'
restore
estimates use `rmodel'
keep if !train
predict double rcate_raw
gen double rcate = round(rcate_raw, 1e-8)
gaincurve ex7_15 sales discounts rcate

* ---- R-learner on simulated data (draws from Python), 10 consecutive folds
cipcsv ch07_rlearner.csv sim
gen byte fold = floor((_n - 1)/500)
gen double t_res = .
gen double y_res = .
forvalues k = 0/9 {
    quietly regress t c.x_c##c.x_c##c.x_c if fold != `k'
    predict double h, xb
    quietly replace t_res = t - h if fold == `k'
    drop h
    quietly regress y c.x_c##c.x_c##c.x_c i.x_h if fold != `k'
    predict double h, xb
    quietly replace y_res = y - h if fold == `k'
    drop h
}
regress y_res t_res
pex ex7_16
gen double y_star = y_res/t_res
gen double weight = t_res^2
local out
forvalues x = 1/3 {
    quietly summarize y_star [aweight = weight] if x_h == `x'
    local out `out' x_h`x' `r(mean)'
}
pnum ex7_17 `out'

parity_close
