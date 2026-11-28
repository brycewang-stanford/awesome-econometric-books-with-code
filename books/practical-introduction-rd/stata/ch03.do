* Foundations (2020), Section 3: RD plots -- Stata reference run of
* CIT_2020_CUP_polecon.do (Meyersson 2014).
clear all
do cit_setup.do
parity_open ch03
use "$cit/CIT_2020_CUP_polecon.dta", clear

* Table 2  Partition of the Islamic margin of victory into 40 bins of equal length
preserve
rdplot Y X, nbins(20 20) genvars support(-100 100) hide
pbins sec3_2_tab
restore

* Figure 6  RD plot with 40 bins of equal length
rdplot Y X, nbins(20 20) binselect(esmv) hide
prplot sec3_6_fig

* Snippet 2 (Figure 7a)  40 evenly spaced bins
rdplot Y X, nbins(20 20) binselect(es) hide
prplot ex3_2
* Snippet 3 (Figure 7b)  40 quantile-spaced bins
rdplot Y X, nbins(20 20) binselect(qs) hide
prplot ex3_3
* Snippet 4 (Figure 8)  IMSE-optimal evenly spaced bins
rdplot Y X, binselect(es) hide
prplot ex3_4
* Snippet 5 (Figure 9)  IMSE-optimal quantile-spaced bins
rdplot Y X, binselect(qs) hide
prplot ex3_5
* Snippet 6 (Figure 10)  Mimicking-variance evenly spaced bins
rdplot Y X, binselect(esmv) hide
prplot ex3_6
* Snippet 7 (Figure 11)  Mimicking-variance quantile-spaced bins
rdplot Y X, binselect(qsmv) hide
prplot ex3_7
parity_close
