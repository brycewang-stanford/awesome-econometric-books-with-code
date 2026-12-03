* Ding, Chapter 5 -- Stata reference run (reads the draws of ch05_stratified_experiments.py).
clear all
do dn_setup.do
parity_open ch05

capture program drop neyman_sre
program define neyman_sre, rclass
    * neyman_sre y z strata: stratified difference in means and Neyman variance
    args y z s
    tempvar g
    quietly egen `g' = group(`s')
    quietly summarize `g'
    local K = r(max)
    quietly count
    local N = r(N)
    local tau = 0
    local var = 0
    forvalues k = 1/`K' {
        quietly summarize `y' if `g' == `k' & `z' == 1
        local m1 = r(mean)
        local v1 = r(Var) / r(N)
        local n1 = r(N)
        quietly summarize `y' if `g' == `k' & `z' == 0
        local pik = (`n1' + r(N)) / `N'
        local tau = `tau' + `pik' * (`m1' - r(mean))
        local var = `var' + `pik'^2 * (`v1' + r(Var) / r(N))
    }
    return scalar tau = `tau'
    return scalar se = sqrt(`var')
end

capture program drop stat_sre
program define stat_sre, rclass
    * tau_S and W_S of the Pennsylvania data
    quietly count
    local N = r(N)
    local tau = 0
    local W = 0
    forvalues k = 0/5 {
        quietly count if quarter == `k'
        if r(N) == 0 continue
        local nk = r(N)
        local pik = `nk' / `N'
        quietly summarize y if quarter == `k' & treatment == 1
        local m1 = r(mean)
        local n1 = r(N)
        quietly summarize y if quarter == `k' & treatment == 0
        local tau = `tau' + `pik' * (`m1' - r(mean))
        quietly ranksum y if quarter == `k', by(treatment)
        * rank sum of the treated within the stratum, minus its minimum
        local W = `W' + (`nk'*(`nk'+1)/2 - r(sum_obs) - `n1'*(`n1'+1)/2) / `pik'
    }
    return scalar tau = `tau'
    return scalar W = `W'
end

use "$dd/Penn46.dta", clear
generate double y = log(duration)
stat_sre
pnum sec5_2_stats tau r(tau) W r(W)
set seed 5
tempfile perm
preserve
permute treatment tau=r(tau) W=r(W), reps(1000) strata(quarter) nodots saving(`perm'): stat_sre
matrix O = r(b)
use `perm', clear
quietly count if tau <= O[1,1]
psc sec5_2_frt_tau r(N)/_N
quietly count if W <= O[1,2]
psc sec5_2_frt_W r(N)/_N
restore
neyman_sre y treatment quarter
pnum sec5_3_penn est r(tau) se r(se)

mata:
void sresim(string scalar name, real scalar K, real scalar nk, real scalar lograte)
{
    real colvector y0, y1, x, tau, var, m1, m0, v1, v0, n1, n0
    real matrix Z, zk, yk
    real scalar k, N, pik
    N = K * nk
    y0 = dn_draws(name, N, 1)
    Z = dn_draws(name, 10000, N, N)
    y1 = y0 :+ 1
    tau = J(10000, 1, 0); var = J(10000, 1, 0)
    for (k = 1; k <= K; k++) {
        zk = Z[., ((k-1)*nk+1)..(k*nk)]
        yk = zk :* y1[((k-1)*nk+1)..(k*nk)]' + (1 :- zk) :* y0[((k-1)*nk+1)..(k*nk)]'
        n1 = rowsum(zk); n0 = nk :- n1
        m1 = rowsum(zk :* yk) :/ n1; m0 = rowsum((1 :- zk) :* yk) :/ n0
        v1 = rowsum(zk :* (yk :- m1):^2) :/ (n1 :- 1)
        v0 = rowsum((1 :- zk) :* (yk :- m0):^2) :/ (n0 :- 1)
        pik = nk / N
        tau = tau + pik * (m1 - m0)
        var = var + pik^2 * (v1 :/ n1 + v0 :/ n0)
    }
    st_numscalar("r_mean", mean(tau)); st_numscalar("r_var", variance(tau)); st_numscalar("r_est", mean(var))
}
sresim("ch05_large", 5, 80, 0)
end
pnum sec5_3_large mean r_mean var r_var est_var r_est
mata: sresim("ch05_small", 50, 8, 1)
pnum sec5_3_small mean r_mean var r_var est_var r_est

* 5.4.1: the book's numbers
local n11 = 106
local n10 = 120
local n21 = 98
local n20 = 85
local y11 = 98/`n11'
local y10 = 115/`n10'
local y21 = 76/`n21'
local y20 = 69/`n20'
local v1 = `y11'*(1-`y11')/`n11' + `y10'*(1-`y10')/`n10'
local v2 = `y21'*(1-`y21')/`n21' + `y20'*(1-`y20')/`n20'
local w1 = (`n11'+`n10')/(`n11'+`n10'+`n21'+`n20')
local w2 = 1 - `w1'
local y1c = 174/204
local y0c = 184/205
pnum sec5_4_post est1 `y11'-`y10' est2 `y21'-`y20' est `w1'*(`y11'-`y10')+`w2'*(`y21'-`y20') est_crude `y1c'-`y0c' se1 sqrt(`v1') se2 sqrt(`v2') se sqrt(`w1'^2*`v1'+`w2'^2*`v2') se_crude sqrt(`y1c'*(1-`y1c')/204+`y0c'*(1-`y0c')/205)

use "$dd/chong.dta", clear
keep if treatment != "Soccer Player"
generate z = treatment == "Physician"
neyman_sre gradesq34 z class_level
pnum sec5_4_chong_strat est r(tau) se r(se) t r(tau)/r(se) p 2*normal(-abs(r(tau)/r(se)))
egen sps = group(class_level anemic_base_re)
neyman_sre gradesq34 z sps
pnum sec5_4_chong_post est r(tau) se r(se) t r(tau)/r(se) p 2*normal(-abs(r(tau)/r(se)))
parity_close
