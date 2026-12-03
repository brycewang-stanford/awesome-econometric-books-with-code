* Facure, Chapter 21 -- Meta Learners (ch21.do). Linear learners.
clear all
do fb_setup.do
parity_open ch21

fbcsv invest_email_rnd.csv
gen byte test = 1
tempfile rnd
save `rnd'
fbcsv invest_email_biased.csv
gen byte test = 0
append using `rnd'
local X age income insurance invested

* S-learner: the coefficient of the treatment
regress converted `X' em1 if !test
pnum ex21_1 cate _b[em1]

* T-learner
regress converted `X' if !test & em1 == 0
predict double mu0, xb
regress converted `X' if !test & em1 == 1
predict double mu1, xb
gen double cate = mu1 - mu0
preserve
keep if test
gaincurve ex21_2 converted em1 cate
restore
preserve
keep if !test
gaincurve ex21_3 converted em1 cate
restore

* X-learner
logit em1 `X' if !test
predict double ps, pr
gen double d = cond(em1 == 0, mu1 - converted, converted - mu0)
regress d `X' if !test & em1 == 0
predict double tau0, xb
regress d `X' if !test & em1 == 1
predict double tau1, xb
gen double cate_x = ps*tau0 + (1 - ps)*tau1
quietly summarize cate_x if test
pnum ex21_5 mean_cate_test r(mean) sd_cate_test r(sd)
preserve
keep if test
gaincurve ex21_4 converted em1 cate_x
restore

parity_close
