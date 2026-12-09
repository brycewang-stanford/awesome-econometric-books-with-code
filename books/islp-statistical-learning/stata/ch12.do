* ISLP, lab of Chapter 12 (unsupervised learning) -- Stata reference run
* (ch12.do): the principal components of USArrests; k-means and hierarchical
* clustering of the lab's simulated data ($isl/draws/ch12_sim.csv, written by
* the chapter script).
clear all
do isl_setup.do
parity_open ch12

use "$isl/USArrests.dta", clear
local vars Murder Assault UrbanPop Rape
local args
foreach v of local vars {
    quietly summarize `v'
    local args `args' mean_`v' `r(mean)'
}
foreach v of local vars {
    quietly summarize `v'
    local args `args' var_`v' `r(Var)'
}
pnum sec12_5_1_moments `args'
pca `vars'
matrix L = e(L)
matrix Ev = e(Ev)
local args
forvalues i = 1/4 {
    local s = cond(L[1, `i'] < 0, -1, 1)
    forvalues k = 1/4 {
        local args `args' pc`i'_`: word `k' of `vars'' `=`s' * L[`k', `i']'
    }
}
pnum sec12_5_1_loadings `args'
local args
forvalues i = 1/4 {
    local args `args' var_pc`i' `=Ev[1, `i'] * _N / (_N - 1)'
}
forvalues i = 1/4 {
    local args `args' ratio_pc`i' `=Ev[1, `i'] / 4'
}
pnum sec12_5_1_variance `args'

* --- 12.5.3 k-means from the first K rows (Lloyd), Euclidean distance
import delimited using "$isl/draws/ch12_sim.csv", clear asdouble
foreach K in 2 3 {
    cluster kmeans x1 x2, k(`K') start(firstk) measure(L2) name(km`K')
    local args
    local wss 0
    forvalues g = 1/`K' {
        foreach v in x1 x2 {
            quietly summarize `v' if km`K' == `g'
            local m`v' = r(mean)
            local wss = `wss' + r(Var) * (r(N) - 1)
        }
        local args `args' size`g' `r(N)' c`g'_x1 `mx1' c`g'_x2 `mx2'
    }
    pnum sec12_5_3_kmeans`K' tot_withinss `wss' `args'
}

* --- 12.5.3 hierarchical clustering: merge heights in increasing order, and
* the sizes of the four clusters, largest first
capture program drop hcexport
program define hcexport
    syntax name(name=id), hc(name) [cut]
    preserve
    keep if !missing(`hc'_hgt)
    sort `hc'_hgt
    local args
    forvalues j = 1/`=_N' {
        local args `args' h`j' `=`hc'_hgt[`j']'
    }
    restore
    if "`cut'" != "" {
        cluster generate g4__ = groups(4), name(`hc')
        preserve
        contract g4__
        gsort -_freq
        forvalues j = 1/4 {
            local args `args' s`j' `=_freq[`j']'
        }
        restore
        drop g4__
    }
    pnum `id' `args'
end
foreach m in complete average single {
    cluster `m'linkage x1 x2, measure(L2) name(hc_`m')
    hcexport sec12_5_3_hc_`m', hc(hc_`m') cut
}
foreach v in x1 x2 {
    quietly summarize `v'
    generate double z`v' = (`v' - r(mean)) / (r(sd) * sqrt((r(N) - 1) / r(N)))
}
cluster completelinkage zx1 zx2, measure(L2) name(hc_scaled)
hcexport sec12_5_3_hc_scaled, hc(hc_scaled)

parity_close
