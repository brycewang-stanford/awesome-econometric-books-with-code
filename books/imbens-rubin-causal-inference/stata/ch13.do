* Imbens and Rubin, chapters 13-21 -- Stata reference run for ch13_21_observational.py
* (reads the subclassification blocks the chapter script writes to the data cache)
clear all
do ir_setup.do
parity_open ch13

local covs age education black hispanic married nodegree re74 re75 u74 u75

* -- chapter 13: stepwise selection of the propensity score --
capture program drop irsel
program define irsel, rclass
    * irsel "<current terms>" "<candidates>" <threshold>
    args current cands thr
    quietly logit treat `current'
    local base = e(ll)
    while "`cands'" != "" {
        local best
        local bestlr = -1
        foreach c of local cands {
            quietly logit treat `current' `c'
            local lr = 2 * (e(ll) - `base')
            if `lr' > `bestlr' {
                local bestlr = `lr'
                local best `c'
            }
        }
        if `bestlr' <= `thr' continue, break
        local current `current' `best'
        local cands : list cands - best
        quietly logit treat `current'
        local base = e(ll)
    }
    return local terms `current'
end

ir_lalonde cps
irsel "re74 re75 u74 u75" "age education black hispanic married nodegree" 1
local linear `r(terms)'
display "linear: `linear'"
local cont age education re74 re75
local quad
foreach a of local linear {
    if `: list a in cont' {
        quietly generate double `a'_sq = `a'^2
        local quad `quad' `a'_sq
    }
}
local n : word count `linear'
forvalues i = 1/`n' {
    forvalues j = `=`i'+1'/`n' {
        local a : word `i' of `linear'
        local b : word `j' of `linear'
        quietly generate double `a'_x_`b' = `a' * `b'
        quietly summarize `a'_x_`b'
        if r(sd) > 0 local quad `quad' `a'_x_`b'
        else drop `a'_x_`b'
    }
}
irsel "`linear'" "`quad'" 2.71
local final `r(terms)'
display "final: `final'"
logit treat `final'
pex ex13_1_ps
predict double ps, pr
predict double lps, xb

* -- chapter 14: normalized differences and log ratios of standard deviations --
local nd
local ls
foreach v in age education re74 re75 lps {
    quietly summarize `v' if treat == 1
    local m1 = r(mean)
    local v1 = r(Var)
    quietly summarize `v' if treat == 0
    local nd `nd' nd_`v' ((`m1'-(`=r(mean)'))/sqrt((`v1'+`=r(Var)')/2))
    local ls `ls' lsd_`v' (0.5*ln(`v1'/`=r(Var)'))
}
pnum ex14_1_normdiff `nd'
pnum ex14_2_logsd `ls'
local nd
foreach v in black hispanic married nodegree u74 u75 {
    quietly summarize `v' if treat == 1
    local m1 = r(mean)
    local v1 = r(Var)
    quietly summarize `v' if treat == 0
    local nd `nd' nd_`v' ((`m1'-(`=r(mean)'))/sqrt((`v1'+`=r(Var)')/2))
}
pnum ex14_3_normdiff_bin `nd'

* -- chapter 16: optimal trimming (Crump, Hotz, Imbens and Mitnik 2009) --
mata:
e = st_data(., "ps")
g = sort(1 :/ (e :* (1 :- e)), 1)
n = rows(g)
if (g[n] <= 2 * mean(g)) alpha = 0
else {
    k = (1::n)
    cs = runningsum(g)
    run = 2 * cs :/ k
    idx = selectindex((g[1::n-1] :<= run[1::n-1]) :& (run[1::n-1] :< g[2::n]))
    obj = cs[idx] :/ (k[idx]:^2)
    pick = idx[selectindex(obj :<= min(obj) * (1 + 1e-12))[1]]
    gam = max((run[pick], 4))
    alpha = 0.5 - sqrt(0.25 - 1 / gam)
}
st_numscalar("alpha", alpha)
end
display "alpha = " alpha
keep if ps >= alpha & ps <= 1 - alpha
quietly count
local n = r(N)
quietly count if treat == 1
local n1 = r(N)
quietly summarize ps
pnum ex16_1_trim n `n' n_treated `n1' n_control (`n'-`n1') ps_min r(min) ps_max r(max)

* -- chapter 19: IPW (ATT) and AIPW (ATE) on the trimmed sample --
teffects ipw (re78) (treat `covs', logit), atet
pest ex19_1_ipw_att _b[ATET:r1vs0.treat] _se[ATET:r1vs0.treat]
teffects aipw (re78 `covs') (treat `covs', logit), ate
pest ex19_2_aipw_ate _b[ATE:r1vs0.treat] _se[ATE:r1vs0.treat]

* -- chapter 17: blocking estimator on the blocks of the chapter script --
preserve
import delimited using "$ird/derived/ch17_blocks.csv", clear asdouble
quietly count
local N = r(N)
local tau = 0
local var = 0
levelsof block, local(blocks)
local nb : word count `blocks'
foreach j of local blocks {
    quietly summarize re78 if block == `j' & treat == 1
    local m1 = r(mean)
    local v1 = r(Var) / r(N)
    local n1 = r(N)
    quietly summarize re78 if block == `j' & treat == 0
    local w = (`n1' + r(N)) / `N'
    local tau = `tau' + `w' * (`m1' - r(mean))
    local var = `var' + `w'^2 * (`v1' + r(Var) / r(N))
}
pest ex17_1_subclass `tau' sqrt(`var')
psc ex17_2_nblocks `nb'
restore

* -- chapter 18: bias-adjusted nearest-neighbour matching --
ir_lalonde cps
teffects nnmatch (re78 `covs') (treat), atet nneighbor(1) biasadj(`covs')
pest ex18_1_att_m1 _b[ATET:r1vs0.treat] _se[ATET:r1vs0.treat]
teffects nnmatch (re78 `covs') (treat), atet nneighbor(4) biasadj(`covs')
pest ex18_2_att_m4 _b[ATET:r1vs0.treat] _se[ATET:r1vs0.treat]
teffects nnmatch (re78 `covs') (treat), ate nneighbor(1) biasadj(`covs')
pest ex18_3_ate_m1 _b[ATE:r1vs0.treat] _se[ATE:r1vs0.treat]
local pc age education black hispanic married nodegree re74 u74
teffects nnmatch (re75 `pc') (treat), atet nneighbor(1) biasadj(`pc')
pest ex21_1_pseudo_cps _b[ATET:r1vs0.treat] _se[ATET:r1vs0.treat]
ir_lalonde psid
teffects nnmatch (re78 `covs') (treat), atet nneighbor(1) biasadj(`covs')
pest ex18_4_att_psid _b[ATET:r1vs0.treat] _se[ATET:r1vs0.treat]
teffects nnmatch (re75 `pc') (treat), atet nneighbor(1) biasadj(`pc')
pest ex21_2_pseudo_psid _b[ATET:r1vs0.treat] _se[ATET:r1vs0.treat]

parity_close
