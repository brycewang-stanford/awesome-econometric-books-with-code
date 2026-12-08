* Imbens and Rubin, chapters 5-7 -- Stata reference run for ch05_07_randomized.py
clear all
do ir_setup.do
parity_open ch05

ir_nsw
local covs age education black hispanic married nodegree re74 re75 u74 u75

* -- chapter 5: Fisher exact p-values (5,000 random assignments) --
capture program drop irstat
program define irstat, rclass
    * difference in means, rank-sum statistic and KS statistic of re78 by treat
    quietly summarize re78 if treat == 1
    local m1 = r(mean)
    local n1 = r(N)
    quietly summarize re78 if treat == 0
    return scalar dm = `m1' - r(mean)
    tempvar rk
    quietly egen double `rk' = rank(re78)
    quietly summarize `rk' if treat == 1
    return scalar rs = r(sum) - `n1' * (_N + 1) / 2
    quietly ksmirnov re78, by(treat)
    return scalar ks = r(D)
end

capture program drop irfep
program define irfep
    * irfep <id> <stat> <seed>: two-sided permutation p-value, 5000 draws
    args id s seed
    irstat
    local obs = r(`s')
    preserve
    set seed `seed'
    tempfile perm
    quietly permute treat T=r(`s'), reps(5000) nodots saving(`perm'): irstat
    use `perm', clear
    quietly count if abs(T) >= abs(`obs') - 1e-10 * max(1, abs(`obs'))
    psc `id' r(N) / _N
    restore
end

irstat
psc ex5_1_stat r(dm)
psc ex5_2_stat r(rs)
psc ex5_3_stat r(ks)
irfep ex5_1_fep dm 20150
irfep ex5_2_fep_rank rs 20151
irfep ex5_3_fep_ks ks 20152

* -- chapter 6: Neyman --
ttest re78, by(treat) unequal
pest ex6_1_neyman (r(mu_2)-r(mu_1)) r(se)
ttest re78 if u75 == 1, by(treat) unequal
pest ex6_2_neyman_u75 (r(mu_2)-r(mu_1)) r(se)
ttest re78 if u75 == 0, by(treat) unequal
pest ex6_3_neyman_e75 (r(mu_2)-r(mu_1)) r(se)

* -- chapter 7: regression --
regress re78 treat, vce(robust)
pex ex7_1_reg
regress re78 treat `covs', vce(robust)
pex ex7_2_reg_cov
local cx
local ix
foreach v of local covs {
    quietly summarize `v'
    quietly generate double c_`v' = `v' - r(mean)
    quietly generate double i_`v' = treat * c_`v'
    local cx `cx' c_`v'
    local ix `ix' i_`v'
}
regress re78 treat `cx' `ix', vce(hc2)
pest ex7_3_lin _b[treat] _se[treat]

parity_close
