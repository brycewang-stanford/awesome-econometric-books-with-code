* Rey, Arribas-Bel and Wolf, Chapter 10 -- clustering and regionalization (ch10.do).
* Moran's I of the clustering variables with the queen contiguity of the San
* Diego tracts; reads sd_tracts.csv and sd_queen.csv, which
* ch10_clustering_and_regionalization.py writes to $gds.
clear all
do gds_setup.do
parity_open ch10

import delimited using "$gds/sd_tracts.csv", clear asdouble case(preserve)
local n = _N
gds_readw sd_queen `n' Wq
mata: Wq = gds_rowstd(Wq)
local list
foreach v in median_house_value pct_white pct_rented pct_hh_female pct_bachelor median_no_rooms income_gini median_age tt_work {
    mata: st_numscalar("I_`v'", gds_moran(st_data(., "`v'"), Wq)[1])
    local list `list' `v' I_`v'
}
pnum sec10_2_moran `list'

parity_close
