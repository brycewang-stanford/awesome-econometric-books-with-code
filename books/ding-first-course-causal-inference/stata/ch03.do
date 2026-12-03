* Ding, Chapter 3 -- Stata reference run.
clear all
do dn_setup.do
parity_open ch03
use "$dd/lalonde.dta", clear

capture program drop frtstats
program define frtstats, rclass
    quietly ttest re78, by(treat) reverse
    return scalar t_eq = r(t)
    local p_eq = r(p)
    quietly ttest re78, by(treat) unequal reverse
    return scalar t_uneq = r(t)
    local p_uneq = r(p)
    * rank sum of the treated (the second group) minus its minimum
    quietly count if treat == 1
    local n1 = r(N)
    local N = _N
    quietly ranksum re78, by(treat)
    return scalar W = `N'*(`N'+1)/2 - r(sum_obs) - `n1'*(`n1'+1)/2
    local p_w = 2*normal(-abs(r(z)))
    quietly ksmirnov re78, by(treat)
    return scalar D = r(D)
    return scalar p_eq = `p_eq'
    return scalar p_uneq = `p_uneq'
    return scalar p_w = `p_w'
    return scalar p_ks = r(p)
end

frtstats
pnum sec3_4_stats t_eq r(t_eq) t_uneq r(t_uneq) W r(W) D r(D)
pnum sec3_4_asym t_eq r(p_eq) t_uneq r(p_uneq) W r(p_w) D r(p_ks)

set seed 3
tempfile perm
permute treat t_eq=r(t_eq) t_uneq=r(t_uneq) W=r(W) D=r(D), reps(10000) nodots saving(`perm'): frtstats
* one-sided p-values: the share of permutations at least as large as the observed statistic
matrix O = r(b)
use `perm', clear
local j = 0
foreach s in t_eq t_uneq W D {
    local ++j
    quietly count if `s' >= O[1,`j'] - 1e-12
    psc sec3_4_frt_`s' r(N)/_N
}
parity_close
