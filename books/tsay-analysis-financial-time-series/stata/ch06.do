* Tsay, Analysis of Financial Time Series, 3rd ed., Chapter 6 (ch06.do).
clear all
do af_setup.do
parity_open ch06

* 6.7 estimation of mu and sigma of a geometric Brownian motion
import delimited using "$csv/d-ibmy98.csv", clear asdouble
psumd sec6_7_ibm_moments rtn
quietly summarize rtn
scalar sigma = r(sd) / sqrt(1/252)
file write pfile "sec6_7_ibm_gbm,vol," %21.0g (sigma) ",0" _n
file write pfile "sec6_7_ibm_gbm,drift," %21.0g (r(mean)*252 + sigma^2/2) ",0" _n

parity_close
