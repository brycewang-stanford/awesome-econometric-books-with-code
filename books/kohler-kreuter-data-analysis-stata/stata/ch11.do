* Kohler, Kreuter and Haensch, Data Analysis Using Stata, 4th ed.
* Chapter 11 -- Reading and writing data: importing text files in several
* formats, combining data sets (merge), reshaping and collapsing.
* Each imported or combined data set is checked through its summarize lines.
clear all
do kk_setup.do
parity_open ch11

local v area pop_total pop_male pop_female pop_dens

* comma-separated, no header (Bavaria's population is missing)
import delimited state `v' using "$dd/popst1.raw", clear varnames(nonames)
psumm sec11_1_popst1 `v'
* comma-separated with variable names in the first line
import delimited using "$dd/popst2.raw", clear varnames(1)
psumm sec11_1_popst2 `v'
* free format, one observation over two lines
infile str22 state `v' using "$dd/popst3.raw", clear
psumm sec11_1_popst3 `v'
* tab-separated, read with a dictionary (the dictionaries name the raw file
* without a path, so read them from the data folder)
local here = c(pwd)
quietly cd "$dd"
infile using popst5kkh.dct, clear
psumm sec11_1_popst5 `v'
* fixed format, read with a dictionary of column positions
infile using popst6kkh.dct, clear
quietly cd "`here'"
psumm sec11_1_popst6 `v'

* merge: the 1984 person file, its equivalent-income file and the household file
use "$dd/kkhsoep/ap", clear
merge 1:1 pid using "$dd/kkhsoep/apequiv"
quietly count if _merge == 3
pnum sec11_2_merge both r(N) N _N
drop _merge
merge m:1 hid_1984 using "$dd/kkhsoep/ahbrutto"
forvalues m = 1/3 {
    quietly count if _merge == `m'
    pnum sec11_2_merge_hh m`m' r(N)
}
psumm sec11_2_merged ap6801 i1110184 if ap6801 >= 0 & _merge == 3

* collapse: population by state from the communities (crpop.do)
use "$dd/communities", clear
collapse (sum) kmsq n n_male n_female, by(state_name)
generate pop_dens = n/kmsq
psumm sec11_3_collapse kmsq n n_male n_female pop_dens

* reshape and collapse: mean life satisfaction and income by year (crdata2.do)
use "$dd/data2w", clear
keep pid lsat* hhinc* dweight
reshape long lsat hhinc, i(pid) j(wave)
pnum sec11_4_reshape N _N
collapse lsat hhinc [aw = dweight], by(wave)
forvalues j = 1/`=_N' {
    pnum sec11_4_agg_lsat w`=wave[`j']' lsat[`j']
    pnum sec11_4_agg_hhinc w`=wave[`j']' hhinc[`j']
}

parity_close
