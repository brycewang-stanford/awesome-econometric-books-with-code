* Hardin and Hilbe (2018), Chapter 6 -- the gamma family (gamma.do).
clear all
do hh_setup.do
parity_open ch06

* 6.2 reciprocal link: claims data with frequency weights
use "$hh/claims", clear
glm y i.pa i.cg i.va [fw=number], family(gamma) irls $irtight
pglm ex6_2_irls, noll
predict double anscombe, anscombe
* the rows of the estimation sample, in data order (five rows have no claims)
local k = 0
forvalues i = 1/`=_N' {
    if missing(anscombe[`i']) continue
    local ++k
    pnum ex6_2_anscombe m`k' anscombe[`i']
}
* 6.3 ML estimation
glm y i.pa i.cg i.va [fw=number], family(gamma) nolog $tight
pglm ex6_3, noll

* 6.4 log-gamma models
use "$hh/cancer", clear
glm studytime age i.drug, family(gamma) link(log) irls nolog $irtight
pglm ex6_4_irls, noll
glm studytime age i.drug, family(gamma) link(log) nolog $tight
pglm ex6_4, noll

* 6.5 identity-gamma models
glm studytime age i.drug, family(gamma) link(identity) irls nolog $irtight
pglm ex6_5_irls, noll
glm studytime age i.drug, family(gamma) link(identity) nolog $tight
pglm ex6_5, noll

* 6.6 the gamma model for survival analysis: scale(1) and the exponential model
glm studytime age i.drug, family(gamma) link(log) scale(1) nolog $tight
pglm ex6_6_scale1, noll
stset studytime
streg age i.drug, nohr distribution(exponential) nolog
pex ex6_6_streg

parity_close
