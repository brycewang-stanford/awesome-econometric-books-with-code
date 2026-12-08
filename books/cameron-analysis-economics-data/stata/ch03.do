* Cameron, Analysis of Economics Data (2022)
* Chapter 3 -- the sample mean (aed_ch03.do).
* Before this do-file: python ch03_sample_mean.py (writes the random draws to
* $dd/csv/ch03_*.csv; Stata and NumPy draw different random numbers).
clear all
do aed_setup.do
parity_open ch03

* --- 3.2 one sample of 30 coin tosses (draws from Python)
import delimited using "$dd/csv/ch03_toss.csv", clear asdouble
psumm sec3_2_toss x

* the book's 400 sample means
use "$dd/AED_COINTOSSMEANS.DTA", clear
psumm sec3_2_means xbar stdev numobs

* --- 3.4 1880 Census: 100 sample means of age
use "$dd/AED_CENSUSAGEMEANS.DTA", clear
psumm sec3_4_census mean stdev numobs

* --- 3.7 computer generation: x ~ U(3,9), y ~ N(5,4)
import delimited using "$dd/csv/ch03_xy.csv", clear asdouble
psumm sec3_7_xy x y

* 400 samples of 30 tosses (simulate ..., reps(400): onesample)
import delimited using "$dd/csv/ch03_tosses.csv", clear asdouble
collapse (mean) xbar=x (sd) stdev=x (count) numobs=x, by(sample)
psumm sec3_7_sim xbar stdev numobs

parity_close
