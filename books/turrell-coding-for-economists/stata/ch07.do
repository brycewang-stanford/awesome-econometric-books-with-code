* Coding for Economists -- forecasting: setting up the environment (ch07.do).
clear all
do tc_setup.do
parity_open ch07

* x = 0..12, y = 0 0 0 | 0 1 2 3 4 | 9 8 7 6 5; target y[t+3]
clear
set obs 13
gen double x = _n - 1
gen double y = cond(_n <= 3, 0, cond(_n <= 8, _n - 4, 18 - _n))
gen double y_h = y[_n + 3]
drop if missing(y_h)
regress y_h x in 1/5, noconstant
pex sec7_1_fit
predict double pred
gen double e2 = (pred - y_h)^2
quietly summarize e2 in 1/5
scalar is = sqrt(r(mean))
quietly summarize e2 in 6/10
pnum sec7_2_rmse in_sample is out_of_sample sqrt(r(mean))

parity_close
