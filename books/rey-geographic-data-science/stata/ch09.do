* Rey, Arribas-Bel and Wolf, Chapter 9 -- spatial inequality dynamics (ch09.do).
* Reads pcincome.csv and pcincome_queen.csv (queen contiguity, binary), which
* ch09_spatial_inequality.py writes to $gds.
clear all
do gds_setup.do
parity_open ch09

import delimited using "$gds/pcincome.csv", clear asdouble case(preserve)
local n = _N
gds_readw pcincome_queen `n' Wq
mata: Wq = gds_rowstd(Wq)

local gini
local theil
local moran
local between
local within
forvalues y = 1969/2017 {
    * plug-in Gini: sum |y_i - y_j| / (2 n^2 mean), from the sorted incomes
    sort y`y'
    generate double rank = _n
    quietly summarize y`y'
    local mu = r(mean)
    generate double iy = rank * y`y'
    quietly summarize iy
    scalar g`y' = 2 * r(sum) / (`n' * `n' * `mu') - (`n' + 1) / `n'
    * Theil T
    generate double t = (y`y' / `mu') * ln(y`y' / `mu')
    quietly summarize t
    scalar t`y' = r(mean)
    * between and within the eight BEA regions
    bysort Region: egen double mg = mean(y`y')
    bysort Region: egen double ng = count(y`y')
    bysort Region: egen double tg = mean((y`y' / mg) * ln(y`y' / mg))
    generate double b = (mg / `mu') * ln(mg / `mu') / `n'
    generate double wthn = (mg / `mu') * tg / `n'
    quietly summarize b
    scalar b`y' = r(sum)
    quietly summarize wthn
    scalar w`y' = r(sum)
    drop rank iy t mg ng tg b wthn
    sort GEOID
    local gini `gini' y`y' g`y'
    local theil `theil' y`y' t`y'
    local between `between' y`y' b`y'
    local within `within' y`y' w`y'
}
* Moran's I with the row-standardised queen weights (data in the exported order)
import delimited using "$gds/pcincome.csv", clear asdouble case(preserve)
forvalues y = 1969/2017 {
    mata: st_numscalar("m`y'", gds_moran(st_data(., "y`y'"), Wq)[1])
    local moran `moran' y`y' m`y'
}
* Spatial Gini (Rey and Smith 2013): the share of the Gini's absolute differences
* between queen neighbours, sum_ij w_ij |y_i - y_j| / (2 n^2 mean), binary weights
gds_readw pcincome_queen `n' Wb
mata: Wb = (Wb :> 0)
local near
forvalues y = 1969/2017 {
    mata: x = st_data(., "y`y'"); X = x * J(1, rows(x), 1)
    mata: st_numscalar("s`y'", sum(Wb :* abs(X - X')) / (2 * rows(x)^2 * mean(x)))
    local near `near' y`y' s`y'
}
pnum sec9_2_gini `gini'
pnum sec9_5_spatial_gini_near `near'
pnum sec9_2_theil `theil'
pnum sec9_3_moran `moran'
pnum sec9_4_theil_between `between'
pnum sec9_4_theil_within `within'

parity_close
