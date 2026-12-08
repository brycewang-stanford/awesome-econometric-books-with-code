* QuantEcon, "Linear Regression in Python": Acemoglu, Johnson and Robinson
* (2001) (ch03.do).
clear all
do qel_setup.do
parity_open ch03

* 3.1 Table 1 data
use "$qel/maketable1.dta", clear
regress logpgp95 avexpr
pex sec3_1
pnum sec3_1_numpy b0 _b[_cons] b1 _b[avexpr]
quietly summarize avexpr if baseco == 1 & !missing(logpgp95, avexpr)
scalar mexpr = r(mean)
lincom _cons + mexpr*avexpr
pnum sec3_1_predict mean_expr mexpr yhat r(estimate)

* 3.2 Table 2
use "$qel/maketable2.dta", clear
regress logpgp95 avexpr
pex sec3_2_m1
regress logpgp95 avexpr lat_abst
pex sec3_2_m2
regress logpgp95 avexpr lat_abst asia africa other
pex sec3_2_m3

* 3.3 2SLS by hand and in one step, baseco == 1
use "$qel/maketable4.dta", clear
keep if baseco == 1
regress avexpr logem4
pex sec3_3_first
predict double predicted_avexpr, xb
regress logpgp95 predicted_avexpr
pex sec3_3_second
ivregress 2sls logpgp95 (avexpr = logem4)
pex sec3_3_iv

* 3.4 Wu-Hausman test by the control-function regression, all of maketable4
use "$qel/maketable4.dta", clear
regress avexpr logem4
pex sec3_4_first
predict double resid if e(sample), residuals
regress logpgp95 avexpr resid
pex sec3_4

parity_close
