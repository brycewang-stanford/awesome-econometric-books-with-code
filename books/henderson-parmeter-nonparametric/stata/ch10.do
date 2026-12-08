* Henderson and Parmeter, Chapter 10 -- Stata reference run for ch10_iv.py
clear all
do anp_setup.do
parity_open ch10

import delimited using "$csv/hp_data_chapter10.csv", clear asdouble
ivregress 2sls y h (k = k1), small
pex ex10_3_iv

parity_close
