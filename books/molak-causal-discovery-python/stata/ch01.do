* Molak, Causal Inference and Discovery in Python, Chapter 1 (ch01.do).
clear all
do cd_setup.do
parity_open ch01

* 1.1 correlation of two children of a confounder
import delimited using "$sim/ch01_abc.csv", clear asdouble
quietly correlate a c
local r = r(rho)
quietly regress c a
pnum ex1_1 r `r' p 2*ttail(e(df_r),abs(_b[a]/_se[a]))

parity_close
