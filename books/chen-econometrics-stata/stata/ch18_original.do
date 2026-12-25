* 陈强《计量经济学及Stata应用》第2版, Chapter 18: the book's own commands
* (Chapter_18.do), run as they are. The parity table does not use these numbers:
* synth, nested sigf(6) stops at a local minimum (pre-1989 RMSPE 1.7963; the
* minimum is 1.7540) and synth rounds the donor weights to three decimals
* before it builds the synthetic outcome. ch18.do solves the same problems with
* a wider search; this file keeps what the book's commands return
* (parity/stata_results/ch18_original.csv, stata/ch18_original_log.txt).
* California's Proposition 99 (Abadie, Diamond and Hainmueller 2010). synth's
* figure and the synth2 graphs are left out (nofigure); synth2's leave-one-out
* and in-time placebo paths are read from its frame() instead.
* Long run: each nested synth takes 10-20 s and the two in-space placebo
* tests refit it for all 38 control states.
clear all
do cq_setup.do
parity_open ch18_original

use "$cq/synth_smoking.dta", clear
xtset state year

* 18.x synth with nested optimization
synth cigsale lnincome age15to24 retprice beer cigsale(1988) cigsale(1980) cigsale(1975), trunit(3) trperiod(1989) ///
    xperiod(1980(1)1988) nested sigf(6)
psc sec18_1_rmspe e(RMSPE)[1,1]
matrix W = e(W_weights)
forvalues i = 1/`=rowsof(W)' {
    pnum sec18_1_w w`=W[`i',1]' W[`i',2]
}
matrix V = e(V_matrix)
forvalues j = 1/`=rowsof(V)' {
    pnum sec18_1_v v`j' V[`j',`j']
}
matrix X = e(X_balance)
forvalues j = 1/`=rowsof(X)' {
    pnum sec18_1_bal synth`j' X[`j',2]
}
matrix YT = e(Y_treated)
matrix YS = e(Y_synthetic)
forvalues t = 1/`=rowsof(YT)' {
    pnum sec18_1_gap g`=1969+`t'' YT[`t',1]-YS[`t',1]
}

sum cigsale if state == 3 & year < 1989
pnum sec18_1_sum mean r(mean) sd r(sd) min r(min) max r(max) N r(N)

* 18.x synth2: in-space placebo test (cutoff 2) and leave-one-out
synth2 cigsale lnincome age15to24 retprice beer cigsale(1988) cigsale(1980) cigsale(1975), trunit(3) trperiod(1989) ///
    xperiod(1980(1)1988) nested sigf(6) placebo(unit cut(2)) loo frame(s2a) nofigure
pnum sec18_2_fit att e(att) rmse e(rmse) r2 e(r2)
* e(mspe): pre MSPE, post MSPE, post/pre ratio, pre MSPE relative to California's, per unit
pmatrix sec18_2_mspe e(mspe)
* e(pval): effect, two-, right- and left-sided p-values per post-treatment year
pmatrix sec18_2_pval e(pval)
frame s2a {
    keep if state == 3 & year >= 1989
    sort year
    quietly ds tr*loomin
    local lo `r(varlist)'
    quietly ds tr*loomax
    local hi `r(varlist)'
    forvalues i = 1/`=_N' {
        pnum sec18_2_loo min`i' `lo'[`i'] max`i' `hi'[`i']
    }
}

* 18.x synth2: in-time placebo test (fake treatment year 1985)
synth2 cigsale lnincome age15to24 retprice beer cigsale(1980) cigsale(1975), trunit(3) trperiod(1989) xperiod(1980(1)1984) ///
    nested sigf(6) placebo(period(1985)) frame(s2b) nofigure
pnum sec18_3_fit att e(att) rmse e(rmse) r2 e(r2)
matrix U = e(U_wt)
local names : rownames U
forvalues i = 1/`=rowsof(U)' {
    local nm : word `i' of `names'
    pnum sec18_3_w `nm' U[`i',1]
}
frame s2b {
    keep if state == 3 & year >= 1985
    sort year
    quietly ds tr*1985
    local v `r(varlist)'
    forvalues i = 1/`=_N' {
        pnum sec18_3_placebo_time eff`i' `v'[`i']
    }
}

* 18.x synth2: mixed placebo test (fake treatment year 1985, cutoff 10)
* In Stata 18 (synth 1.1.x, synth2 2.1.0) this command stops with "convergence not
* achieved" r(430) in the placebo fit for Utah, so nothing is exported unless it runs.
capture noisily synth2 cigsale lnincome age15to24 retprice beer cigsale(1980) cigsale(1975), trunit(3) trperiod(1985) ///
    xperiod(1980(1)1984) postperiod(1985(1)1988) nested placebo(unit cut(10)) sigf(6) nofigure
if _rc == 0 {
    pnum sec18_4_fit att e(att) rmse e(rmse) r2 e(r2)
    pmatrix sec18_4_mspe e(mspe)
    pmatrix sec18_4_pval e(pval)
}
else display as error "synth2 (mixed placebo test) failed with r(" _rc ")"

parity_close
