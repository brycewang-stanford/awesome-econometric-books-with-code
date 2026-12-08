* Henderson and Parmeter, Chapter 9 -- Stata reference run for ch09_semiparametric.py
clear all
do anp_setup.do
parity_open ch09

hpdata
foreach v in y k h {
    bymean `v'
}
gen double trend = year - 1949
regress y k h trend
pex ex9_2_lin_trend
regress y k h
pex ex9_2_lin

parity_close
