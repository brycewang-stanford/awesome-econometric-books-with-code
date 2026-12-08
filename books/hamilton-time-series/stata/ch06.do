* Hamilton, Time Series Analysis, Chapter 6 (RcompHam94 p167.R): the sample
* spectrum of industrial production and R's smoothed spectrum() estimates.
clear all
do ham_setup.do
do ham_mvspec.do
parity_open ch06

import delimited using "$csv/indprod.csv", clear asdouble case(preserve)
gen m = ym(year, month)
format m %tm
tsset m
keep if inrange(m, tm(1947m1), tm(1989m11))
gen double lx = ln(IPMFG6)
gen double g1 = 100 * (lx - L.lx)
gen double g12 = 100 * (lx - L12.lx)

* [6.2.5] from all T-1 sample autocovariances = the demeaned periodogram / 2 pi
pspec IPMFG6, id(ex6_167_raw) taper(0) demean nofast scale(`=1/(2*c(pi))')

* spectrum(x, span=s): spec.pgram with a modified Daniell kernel, taper 0.1,
* linear detrending and fast padding (R's defaults)
pspec IPMFG6, id(ex6_167_daniell_level) spans(10) taper(0.1)
preserve
keep if !missing(g1)
pspec g1, id(ex6_167_daniell_growth) spans(6) taper(0.1)
restore
keep if !missing(g12)
pspec g12, id(ex6_167_daniell_year) spans(20) taper(0.1)

parity_close
