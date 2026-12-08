* Hardin and Hilbe (2018), Chapter 19 -- bivariate and multivariate models (bivariate.do).
* The Frank-copula Poisson counts are drawn in Python (hhsim.py) and read from CSV.
clear all
do hh_setup.do
parity_open ch19

* 19.2 the univariate Poisson fits that start the Frank-copula model
import delimited using "$sim/frank_poisson.csv", clear asdouble
poisson y1 x11 x12, nolog
pex ex19_2_y1
poisson y2 x21 x22, nolog
pex ex19_2_y2

parity_close
