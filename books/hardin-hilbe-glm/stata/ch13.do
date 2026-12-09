* Hardin and Hilbe (2018), Chapter 13 -- the negative binomial family (negbin.do).
clear all
do hh_setup.do
parity_open ch13

* 13.4 negative binomial examples
use "$hh/medpar", clear
nbreg los hmo white type2 type3, irr nolog
pex ex13_4_nbreg
psc ex13_4_nbreg_alpha e(alpha)
glm los hmo white type2 type3, family(nbinomial ml) eform nolog $tight
pglm ex13_4_glm
psc ex13_4_glm_alpha e(a)

* Doll data: alpha held at 0.09414
use "$hh/doll", clear
glm deaths smokes a2-a5, family(nbinomial 0.09414) exposure(pyears) nolog $tight
pglm ex13_4_doll

* simulated NB2 data (drawn in Python), alpha = 0.5
import delimited using "$sim/negbin.csv", clear asdouble
glm nby x1 x2, family(nbinomial ml) nolog $tight
pglm ex13_4_sim
psc ex13_4_sim_alpha e(a)

* NegbinSim: 100 replications (drawn in Python), mean Pearson and deviance dispersions
import delimited using "$sim/negbin_mc.csv", clear asdouble
tempfile mc
save `mc'
matrix R = J(100, 2, .)
forvalues r = 1/100 {
    quietly use `mc' in `=(`r'-1)*10000+1'/`=`r'*10000', clear
    quietly glm nby x1 x2, family(nbinomial ml) $tight
    matrix R[`r',1] = e(dispers_p), e(dispers_s)
}
clear
svmat R
quietly summarize R1
local m1 = r(mean)
quietly summarize R2
pnum ex13_4_mc pearson `m1' deviance r(mean)

* 13.2.3 the canonical link, alpha = 1: model-based, scaled and clustered SEs
use "$hh/medpar", clear
glm los white type2 type3, family(nbinomial 1) link(nbinomial) nolog $tight
pglm ex13_2_canon
glm los white type2 type3, family(nbinomial 1) link(nbinomial) scale(x2) nolog $tight
pglm ex13_2_canon_x2
glm los white type2 type3, family(nbinomial 1) link(nbinomial) vce(cluster provnum) nolog $tight
pglm ex13_2_canon_cluster

parity_close
