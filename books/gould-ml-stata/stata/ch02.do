* Pitblado, Poi and Gould, Maximum Likelihood Estimation with Stata, 5th ed.
* Chapter 2 (Introduction to ml): the book's method-lf evaluators, with
* Stata's built-in command for the same model as a cross-check.
clear all
do ml5_setup.do
parity_open ch02

* 2.x linear regression by ML: mynormal_lf, /lnsigma
use "$data/auto", clear
ml model lf mynormal_lf (mpg = weight displacement) /lnsigma
ml maximize, $tight
pex ex2_1_normal
psc ex2_1_lnsigma _b[/lnsigma]
* the same fit with both equations exported (sp.mle); the first
* equations named mpg and lnsigma (ml calls them eq1 and /lnsigma otherwise)
ml model lf mynormal_lf (mpg: mpg = weight displacement) (lnsigma:)
ml maximize, $tight
peqs ex2_5_mle_normal mpg lnsigma
matrix B0 = e(b)
* mynormal1_lf: sigma itself as the second parameter
ml model lf mynormal1_lf (mpg = weight displacement) /sigma
ml maximize, $tight
psc ex2_1_sigma _b[/sigma]
assert reldif(_b[/sigma], exp(B0[1,4])) < 1e-8
* the same model by OLS (divisor N - k)
regress mpg weight displacement
pex ex2_2_ols

* 2.x probit: myprobit_lf
ml model lf myprobit_lf (foreign = mpg weight)
ml maximize, $tight
pex ex2_3_probit
matrix B0 = e(b)
probit foreign mpg weight
same 1e-6

* 2.x Weibull (accelerated failure time): myweibull_lf
use "$data/cancer", clear
ml model lf myweibull_lf (lneta: studytime died = i.drug age) /lngamma
ml maximize, $tight
pex ex2_4_weibull
psc ex2_4_lngamma _b[/lngamma]
matrix B0 = e(b)
stset studytime, failure(died)
streg i.drug age, distribution(weibull) time
assert reldif(_b[_t:age], B0[1,4]) < 1e-6
assert reldif(_b[/:ln_p], B0[1,6]) < 1e-6

* 2.x heteroskedastic normal: mynormal_lf with an equation for ln sigma
use "$data/auto", clear
ml model lf mynormal_lf (mpg: mpg = weight displacement) (lnsigma: price)
ml maximize, $tight
peqs ex2_6_hetnormal mpg lnsigma
matrix B0 = e(b)
* Stata's built-in command models ln sigma^2 = 2 ln sigma
hetregress mpg weight displacement, het(price) $tight
peqs ex2_7_hetregress mpg lnsigma2
assert reldif(_b[mpg:weight], B0[1,1]) < 1e-6
assert reldif(_b[lnsigma2:price], 2*B0[1,4]) < 1e-5

parity_close
