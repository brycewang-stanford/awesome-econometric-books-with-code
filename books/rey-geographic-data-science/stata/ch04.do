* Rey, Arribas-Bel and Wolf, Chapter 4 -- spatial weights (ch04.do).
* Stata builds its own queen and rook contiguity matrices of the Mexican
* states from the book's shapefile (python gds_data.py downloads it).
clear all
do gds_setup.do
parity_open ch04

local here `c(pwd)'
quietly cd "$gds/.."
capture mkdir stata
quietly cd stata
copy "../mexico/mexicojoin.shp" mexicojoin.shp, replace
copy "../mexico/mexicojoin.dbf" mexicojoin.dbf, replace
spshape2dta mexicojoin, replace
use mexicojoin, clear
sort _ID
spmatrix create contiguity Wq, normalize(none) replace
spmatrix create contiguity Wr, rook normalize(none) replace
quietly cd "`here'"

foreach w in q r {
    spmatrix matafromsp M id = W`w'
    mata: c = rowsum(M :!= 0)
    mata: st_numscalar("links", sum(c)); st_numscalar("cmin", min(c)); st_numscalar("cmean", mean(c)); st_numscalar("cmax", max(c))
    local id = cond("`w'" == "q", "sec4_5_mx_queen", "sec4_5_mx_rook")
    pnum `id' links links min cmin mean cmean max cmax
}

* Moran's I of 1940 GDP per capita with the row-standardised queen matrix
spmatrix matafromsp M id = Wq
mata: m = gds_moran(st_data(., "PCGDP1940"), gds_rowstd(M))
mata: st_numscalar("I", m[1]); st_numscalar("z", (m[1] - m[2]) / sqrt(m[4]))
pnum sec4_5_mx_moran I I z z

parity_close
