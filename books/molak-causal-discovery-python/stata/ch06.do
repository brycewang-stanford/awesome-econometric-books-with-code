* Molak, Causal Inference and Discovery in Python, Chapter 6 (ch06.do).
clear all
do cd_setup.do
parity_open ch06

* 6.1 commute mean
import delimited using "$sim/ch06_commute.csv", clear asdouble
summarize t
pnum ex6_1 mean r(mean)

* 6.2 naive regression; 6.4 front-door product
import delimited using "$sim/ch06_gps_obs.csv", clear asdouble
regress memory gps
pex ex6_2
regress hippocampus gps
scalar bzx = _b[gps]
regress memory gps hippocampus
pnum ex6_4 frontdoor bzx*_b[hippocampus]

* 6.3 experimental regression
import delimited using "$sim/ch06_gps_exp.csv", clear asdouble
regress memory gps
pex ex6_3

* 6.5 IV
import delimited using "$sim/ch06_iv.csv", clear asdouble
ivregress 2sls y (x = z), small
pex ex6_5

parity_close
