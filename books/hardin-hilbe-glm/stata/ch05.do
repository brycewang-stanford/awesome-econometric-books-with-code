* Hardin and Hilbe (2018), Chapter 5 -- the Gaussian family (gauss.do).
clear all
do hh_setup.do
parity_open ch05

* 5.8 relation to OLS
use "$hh/lbw", clear
regress bwt lwt race2 race3 smoke ht ui
pex ex5_8_ols
glm bwt lwt race2 race3 smoke ht ui, $tight
pglm ex5_8
glm bwt lwt race2 race3 smoke ht ui, irls $irtight
pglm ex5_8_irls

* 5.9 beta-carotene (asdouble: pandas reads the text file in double precision)
import delimited using "$hh/beta.txt", clear asdouble
generate female = sex==2
generate pills = vitamin==1 | vitamin==2
glm betap age female pills kcal fat fiber alcohol chol betad, $tight
pglm ex5_9
drop if kcal > 4000
glm betap age female pills kcal fat fiber alcohol chol betad, link(log) nolog $tight
pglm ex5_9_log
generate double logbetap = log(betap)
glm logbetap age female pills kcal fat fiber alcohol chol betad, $tight
pglm ex5_9_lognormal

parity_close
