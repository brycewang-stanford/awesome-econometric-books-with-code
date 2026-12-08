* Hardin and Hilbe (2018), Chapter 4 -- analysis of fit: marginal effects (gof.do).
clear all
do hh_setup.do
parity_open ch04

use "$hh/rwm1984", clear
glm outwork age i.kids, family(binomial) nolog $tight
pglm ex4_7_logit
margins, dydx(*) atmeans
pmg ex4_7_logit_mem
margins, dydx(*)
pmg ex4_7_logit_ame

glm docvis i.outwork age, family(poisson) nolog $tight
pglm ex4_7_pois
margins, dydx(*) atmeans
pmg ex4_7_pois_mem
margins, dydx(*)
pmg ex4_7_pois_ame

glm docvis i.outwork i.kids, family(poisson) nolog $tight
pglm ex4_7_pois2
margins, dydx(kids) atmeans
pmg ex4_7_pois2_kids_mem
margins, dydx(kids)
pmg ex4_7_pois2_kids_ame

glm outwork age i.kids, family(binomial) nolog $tight
margins, dydx(kids)
pmg ex4_7_logit_kids_ame
margins, dydx(kids) atmeans
pmg ex4_7_logit_kids_mem

parity_close
