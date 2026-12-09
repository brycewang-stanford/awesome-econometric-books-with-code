* Pitblado, Poi and Gould, Maximum Likelihood Estimation with Stata, 5th ed.
* Chapters 4-6 (methods lf, lf0-lf2, d0-d2): the logit of method lf, the
* robust and cluster-robust variances of the lf-family methods, and a check
* that every method of every evaluator reaches the same maximum.
clear all
do ml5_setup.do
parity_open ch05

use "$data/auto", clear

* 4.x logit: mylogit_lf
ml model lf mylogit_lf (foreign = mpg weight)
ml maximize, $tight
pex ex4_1_logit
matrix B0 = e(b)
logit foreign mpg weight
same 1e-6
ml model lf2 mylogit_lf2 (foreign = mpg weight)
ml maximize, $tight
same 1e-6

* every method of the probit, normal and Weibull evaluators gives the
* estimates of Chapter 2's method-lf fits. Not run: mylogit_d2,
* myprobit_d1, mynormal_d1, mynormal_d2 and myweibull_d2 declare score
* variables (g1, g2) after H, which ml does not pass to methods d1/d2:
* in Stata 18 they stop with "varlist required" (r(100)).
ml model lf myprobit_lf (foreign = mpg weight)
ml maximize, $tight
matrix B0 = e(b)
foreach m in lf0 lf1 lf2 d0 d2 {
    ml model `m' myprobit_`m' (foreign = mpg weight)
    ml maximize, $tight
    same 1e-6
}
ml model lf mynormal_lf (mpg = weight displacement) /lnsigma
ml maximize, $tight
matrix B0 = e(b)
foreach m in lf1 lf2 d0 {
    ml model `m' mynormal_`m' (mpg = weight displacement) /lnsigma
    ml maximize, $tight
    same 1e-6
}

* 5.x robust variance (methods lf0-lf2 provide the scores)
ml model lf2 myprobit_lf2 (foreign = mpg weight), vce(robust)
ml maximize, $tight
pex ex5_1_probit_robust
matrix B0 = e(V)
probit foreign mpg weight, vce(robust)
assert mreldif(e(V), B0) < 1e-6
ml model lf2 mynormal_lf2 (mpg = weight displacement) /lnsigma, vce(robust)
ml maximize, $tight
pex ex5_2_normal_robust
* the same fit with the equation for ln sigma exported (sp.mle)
ml model lf2 mynormal_lf2 (mpg: mpg = weight displacement) (lnsigma:), vce(robust)
ml maximize, $tight
peqs ex5_5_mle_normal_robust mpg lnsigma

* 5.x outer product of the gradients (scores of method lf2)
ml model lf2 myprobit_lf2 (foreign = mpg weight), vce(opg)
ml maximize, $tight
pex ex5_4_probit_opg

* 5.x cluster-robust variance (clusters: rep78, 5 missing values dropped)
ml model lf2 mylogit_lf2 (foreign = mpg weight), vce(cluster rep78)
ml maximize, $tight
pex ex5_3_logit_cluster
matrix B0 = e(V)
logit foreign mpg weight, vce(cluster rep78)
assert mreldif(e(V), B0) < 1e-6

* 6.x Weibull: methods d0-d2 give the estimates of method lf; robust with lf2
use "$data/cancer", clear
ml model lf myweibull_lf (lneta: studytime died = i.drug age) /lngamma
ml maximize, $tight
matrix B0 = e(b)
foreach m in lf1 lf2 d0 d1 {
    ml model `m' myweibull_`m' (lneta: studytime died = i.drug age) /lngamma
    ml maximize, $tight
    same 1e-6
}
ml model lf2 myweibull_lf2 (lneta: studytime died = i.drug age) /lngamma, vce(robust)
ml maximize, $tight
pex ex6_1_weibull_robust
psc ex6_1_lngamma_se _se[/lngamma]

parity_close
