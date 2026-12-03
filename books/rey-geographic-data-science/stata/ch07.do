* Rey, Arribas-Bel and Wolf, Chapter 7 -- local spatial autocorrelation (ch07.do).
* Reads brexit.csv and brexit_knn8.csv, which ch07_local_autocorrelation.py
* writes to $gds.
clear all
do gds_setup.do
parity_open ch07

import delimited using "$gds/brexit.csv", clear asdouble
local n = _N
gds_readw brexit_knn8 `n' Wb
mata: y = st_data(., "pct_leave")

* Local Moran's I with the row-standardised weights (esda's scaling)
mata: st_store(., st_addvar("double", "Is"), gds_lisa(y, gds_rowstd(Wb)))
* Local G and G* z-values (Ord and Getis 1995), binary weights
mata: st_store(., st_addvar("double", "Gi"), gds_localg(y, Wb, 0))
mata: st_store(., st_addvar("double", "Gs"), gds_localg(y, Wb, 1))

local show E08000012 S12000019 E06000001 E09000001 W06000015
foreach v in Is Gi Gs {
    local list
    foreach c of local show {
        summarize `v' if lad16cd == "`c'", meanonly
        scalar `v'_`c' = r(mean)
        local list `list' `c' `v'_`c'
    }
    summarize `v', meanonly
    scalar `v'_min = r(min)
    scalar `v'_max = r(max)
    local id = cond("`v'" == "Is", "sec7_3_lisa", cond("`v'" == "Gi", "sec7_4_gi", "sec7_4_gi_star"))
    pnum `id' `list' min `v'_min max `v'_max
}

parity_close
