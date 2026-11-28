* Extensions (2024), Section 3: the fuzzy RD design -- Stata reference run
* of the authors' CIT_2024_CUP_fuzzy.do (Londono-Velez, Rodriguez and
* Sanchez 2020, Ser Pilo Paga). The authors' Table 4 and Table 5 loops
* write X, Stata's abbreviation of X1.
clear all
do cit_setup.do
parity_open ch13
use "$cit/CIT_2024_CUP_fuzzy.dta", clear
global covariates "icfes_female icfes_age icfes_urm icfes_stratum icfes_famsize"

* Descriptive statistics (not reported)
psum sec13_0_tab X1 T D Y $covariates

* Figure 8 and Snippet 8  First stage
rdplot D X1, hide
prplot sec13_8_fig
rdrobust D X1
prd ex13_8

* Snippet 9 and Figure 9  Reduced form
rdrobust Y X1
prd ex13_9
rdplot Y X1, p(3) hide
prplot sec13_9_fig

* Snippet 10  Fuzzy RD
rdrobust Y X1, fuzzy(D)
prd ex13_10

* Snippet 11  Window selection with covariates (randomization p-values)
rdwinselect X1 $covariates
prws ex13_11
psc ex13_11_w r(w_right)

* Snippets 12-14  First stage, reduced form and fuzzy RD in the window
rdrandinf D X1, wl(-0.13000107) wr(0.13000107)
prri ex13_12
rdrandinf Y X1, wl(-0.13000107) wr(0.13000107)
prri ex13_13
rdrandinf Y X1, wl(-0.13000107) wr(0.13000107) fuzzy(D tsls)
psc ex13_14 r(obs_stat)
psc ex13_14_asy r(asy_pval)

* Snippet 15  Manipulation test (density test and binomial test)
rddensity X1, bino_w(0.13000107) bino_nw(1)
prdens ex13_15
* (the binomial p-value is only displayed: 63 below and 56 above the cutoff)
count if abs(X1) <= 0.13000107 & X1 >= 0
local k = r(N)
count if abs(X1) <= 0.13000107
bitesti `r(N)' `k' 1/2
psc ex13_15_bino r(p)

* Snippets 16-17  A covariate
rdrobust icfes_female X1, bwselect(cerrd)
prd ex13_16
rdrandinf icfes_female X1, wl(-0.13000107) wr(0.13000107)
prri ex13_17

* Table 4  Covariates, continuity-based (CER-optimal bandwidth)
foreach y of global covariates {
    rdrobust `y' X1, all bwselect(cerrd)
    prd sec13_4_tab_`y'
}

* Table 5  Covariates, local randomization
local window = 0.13000107
foreach y of global covariates {
    ttest `y' if abs(X1) <= `window', by(T)
    psc sec13_5_tab_`y'_t r(t)
    rdrandinf `y' X1, wl(-`window') wr(`window')
    prri sec13_5_tab_`y'
}
parity_close
