* Thompson, Bayesian Analysis with Stata, Chapter 7 (ch07.do).
clear all
do bas_setup.do
parity_open ch07

* 7.2 simulated binomial data (NumPy draws), expanded to 0/1 rows
import delimited using "$csv/ch07_logit.csv", clear asdouble
gen id = _n
expand n
bysort id: gen yb = _n <= y
logit yb x
pex sec7_2_logit
bayes, prior({yb:}, normal(0,16)) rseed(7201) mcmcsize(20000) burnin(5000): logit yb x
pmcmc sec7_2_bayes

* 7.4 broomrape
use "$bas/broomrape.dta", clear
gen plate = _n
gen sr = seed * root
melogit y seed root sr || plate:, binomial(n)
pex sec7_4_melogit
pnum sec7_4_var var_plate _b[/var(_cons[plate])] se_var_plate _se[/var(_cons[plate])]
expand n
bysort plate: gen yb = _n <= y
bayes, prior({yb:}, normal(0,4)) prior({U0:sigma2}, igamma(2,0.5)) ///
    rseed(7401) mcmcsize(20000) burnin(5000): melogit yb seed root sr || plate:
pmcmc sec7_4_bayes

parity_close
