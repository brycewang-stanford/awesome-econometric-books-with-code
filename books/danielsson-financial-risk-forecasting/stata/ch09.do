* Daníelsson, Financial Risk Forecasting, Chapter 9 (ch09.do).
clear all
do frf_setup.do
parity_open ch09

* Listing 9.1: Hill estimator with CT = 100 (index returns of Listing 8.1)
import delimited using "$csv/index.csv", clear asdouble
gen double y = ln(index) - ln(index[_n-1])
drop in 1
sort y
gen double lr = ln(y/y[101]) in 1/100
quietly summarize lr
psc ex9_1_hill 1/r(mean)

parity_close
