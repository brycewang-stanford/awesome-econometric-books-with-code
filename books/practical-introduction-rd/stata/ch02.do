* Cattaneo, Idrobo and Titiunik, A Practical Introduction to Regression
* Discontinuity Designs: Foundations (2020), Section 2 -- Stata reference
* run of the authors' CIT_2020_CUP_polecon.do (Meyersson 2014).
clear all
do cit_setup.do
parity_open ch02
use "$cit/CIT_2020_CUP_polecon.dta", clear

* Figure 3a  Raw comparison of means
rdplot Y X, nbins(2500 500) p(0) hide
prplot sec2_3_figa

* Figure 3b  Local comparison of means
rdplot Y X if abs(X) <= 50, nbins(2500 500) p(4) hide
prplot sec2_3_figb

* Table 1  Descriptive statistics for Meyersson
psum sec2_1_tab Y X T hischshr1520m vshr_islam1994 partycount lpop1994 ///
    ageshr19 ageshr60 sexr shhs merkezi merkezp subbuyuk
parity_close
