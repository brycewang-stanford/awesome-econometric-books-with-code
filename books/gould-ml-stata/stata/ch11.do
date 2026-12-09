* Pitblado, Poi and Gould, Maximum Likelihood Estimation with Stata, 5th ed.
* Chapter 11 (Mata-based likelihood evaluators): the normal model through a
* Mata evaluator, and the bivariate Poisson model of mybipoisson.
clear all
do ml5_setup.do
local here "`c(pwd)'"
* the Mata code compiles into .mo and .mlib files: build them in a scratch
* folder, not in the book's folders
local scratch "`c(tmpdir)'/ml5_mata"
capture mkdir "`scratch'"
quietly cd "`scratch'"
do "`here'/../original/make_mynormal_lf_m.do"
do "`here'/../original/make_lmybipoisson_mlib.do"
quietly cd "`here'"
adopath + "`scratch'"
mata: mata mlib index
do ml5_setup.do
parity_open ch11

* the Mata evaluator gives Chapter 2's normal regression
use "$data/auto", clear
ml model lf mynormal_lf (mpg = weight displacement) /lnsigma
ml maximize, $tight
matrix B0 = e(b)
mynormal_m mpg weight displacement
same 1e-6

* bivariate Poisson of donuts and coffee (equations chosen for this port)
use "$data/donuts", clear
local x miles cubicle bike gym n_stops
* the two univariate Poisson fits that give mybipoisson its initial values
poisson donuts `x'
pex ex11_1_poisson_donuts
poisson coffee `x'
pex ex11_2_poisson_coffee
* the bivariate model (sp.mle with the book's likelihood)
mybipoisson (donuts `x') (coffee `x'), $tight
display "xi0 = " exp(_b[/ln_xi0]) "  ll = " e(ll)
* /ln_xi0 is a free parameter (equation "/"): written out by hand
file write pfile "ex11_3_bipoisson,ln_xi0," %21.0g (_b[/ln_xi0]) "," %21.0g (_se[/ln_xi0]) _n
peqs ex11_3_bipoisson donuts coffee
psc ex11_3_ll e(ll)

parity_close
