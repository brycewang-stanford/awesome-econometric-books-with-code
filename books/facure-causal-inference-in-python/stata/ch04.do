* Facure, Causal Inference in Python, Chapter 4 -- The Unreasonable
* Effectiveness of Linear Regression (ch04.do). Reads the simulated data
* written by ch04_linear_regression.py.
clear all
do cip_setup.do
parity_open ch04

cipcsv rec_ab_test.csv
encode recommender, gen(rec)
regress watch_time i.rec
pex ex4_1

cipcsv risk_data.csv
regress default credit_limit
pex ex4_2
regress default credit_limit wage credit_score1 credit_score2
pex ex4_3
regress credit_limit wage credit_score1 credit_score2
pex ex4_4
predict double credit_limit_res, resid
quietly summarize credit_limit
replace credit_limit_res = credit_limit_res + r(mean)
regress default credit_limit_res
pex ex4_5
regress default wage credit_score1 credit_score2
pex ex4_6
local se_reg = _se[wage]
predict double default_res, resid
quietly summarize default
replace default_res = default_res + r(mean)
regress default_res credit_limit_res
pex ex4_7
* np.std divides by n
quietly regress default wage credit_score1 credit_score2
predict double e1, resid
quietly regress wage credit_score1 credit_score2
predict double e2, resid
quietly summarize e1
local s1 = r(sd)*sqrt((r(N)-1)/r(N))
quietly summarize e2
local s2 = r(sd)*sqrt((r(N)-1)/r(N))
pnum ex4_8 se_regression `se_reg' se_formula `s1'/(`s2'*sqrt(_N-4))

* omitted variable bias
regress default credit_limit
local short = _b[credit_limit]
regress default credit_limit wage
pex ex4_27
local bl = _b[credit_limit]
local bw = _b[wage]
regress wage credit_limit
pex ex4_28
pnum ex4_29 short `short' ovb_formula `bl'+`bw'*_b[credit_limit]

cipcsv ch04_no_pos.csv sim
regress y x if t == 0
pex ex4_9
regress y x if t == 1
pex ex4_10
cipcsv ch04_pos.csv sim
regress y x if t == 0
pex ex4_11
regress y x if t == 1
pex ex4_12

cipcsv spend_data.csv
gen double sqrt_cl = sqrt(credit_limit)
regress spend sqrt_cl
pex ex4_13
regress spend sqrt_cl wage
pex ex4_14
regress sqrt_cl wage
pex ex4_15
predict double cl_sqrt_deb, resid
quietly summarize sqrt_cl
replace cl_sqrt_deb = cl_sqrt_deb + r(mean)
quietly regress spend wage
predict double spend_den, resid
quietly summarize spend
replace spend_den = spend_den + r(mean)
regress spend_den cl_sqrt_deb
pex ex4_16

cipcsv risk_data_rnd.csv
regress default credit_limit
pex ex4_17
foreach b in 200 400 600 800 1000 {
    gen double sb_`b' = credit_score1_buckets == `b'
}
regress default credit_limit sb_200 sb_400 sb_600 sb_800 sb_1000
pex ex4_18
* patsy puts the bucket dummies before the numeric terms
regress default i.credit_score1_buckets credit_limit
pex ex4_19
local out
local num 0
foreach b in 0 200 400 600 800 1000 {
    quietly regress default credit_limit if credit_score1_buckets == `b'
    local out `out' b`b' `=_b[credit_limit]'
    local num = `num' + _b[credit_limit]*e(N)
}
pnum ex4_20 `out' ate `num'/_N
regress default i.credit_score1_buckets c.credit_limit c.credit_limit#i.credit_score1_buckets
pex ex4_21
regress credit_limit i.credit_score1_buckets
pex ex4_24
egen double credit_limit_avg = mean(credit_limit), by(credit_score1_buckets)
gen double cl_dm = credit_limit - credit_limit_avg
regress default cl_dm
pex ex4_25
regress default credit_limit credit_limit_avg
pex ex4_26
regress default i.credit_score1_buckets credit_limit credit_score2
pex ex4_30

cipcsv ch04_variance_weights.csv sim
local num 0
forvalues g = 1/2 {
    quietly regress y t if g == `g'
    local num = `num' + _b[t]*e(N)
}
pnum ex4_22 ate `num'/_N
regress y i.g t
pex ex4_23

cipcsv spend_data_rnd.csv
gen double sqrt_cl = sqrt(credit_limit)
regress spend sqrt_cl
pex ex4_31
regress spend i.credit_score1_buckets sqrt_cl
pex ex4_32

cipcsv ch04_feature_selection.csv sim
regress y t x1 x2 x3
pex ex4_33
regress y t x2 x3
pex ex4_34

parity_close
