* Cattaneo, Idrobo and Titiunik, A Practical Introduction to Regression
* Discontinuity Designs: Extensions (2024), Section 2: the local
* randomization approach -- Stata reference run of the authors'
* CIT_2024_CUP_locrand.do (U.S. Senate data).
clear all
do cit_setup.do
parity_open ch12
use "$cit/CIT_2024_CUP_locrand.dta", clear
global covs "presdemvoteshlag1 demvoteshlag1 demvoteshlag2 demwinprv1 demwinprv2 dmidterm dpresdem dopen"

* Descriptive statistics (not reported)
psum sec12_0_tab X Y T $covs

* Figure 4  RD plot, mimicking-variance evenly spaced bins, p = 3
rdplot Y X, p(3) hide
prplot sec12_4_fig

* Snippet 1  rdrobust with the default options
rdrobust Y X, kernel(triangular) p(1) bwselect(mserd)
prd ex12_1

* Snippet 2  rdrandinf in the ad hoc window [-2.5, 2.5]
rdrandinf Y X, wl(-2.5) wr(2.5) seed(50)
prri ex12_2

* Snippet 3  Bernoulli randomization
gen bern_prob = 1/2 if abs(X) <= 2.5
rdrandinf Y X, wl(-2.5) wr(2.5) seed(50) bernoulli(bern_prob)
prri ex12_3

* Snippet 4  Fisherian confidence interval
rdrandinf Y X, wl(-2.5) wr(2.5) seed(50) ci(0.05 -20(0.10)20)
prri ex12_4
prci ex12_4

* Snippet 5  Window selection with covariates (large-sample p-values)
rdwinselect X $covs, seed(50) wobs(2) approx
prws ex12_5 approx
psc ex12_5_w r(w_right)

* Figure 6  Windows vs. p-values (200 windows)
rdwinselect X $covs, seed(50) wobs(2) nwindows(200) approx
prws sec12_6_fig approx

* Snippet 6  Confidence interval in the selected window (power vs d = 7.414)
rdrandinf Y X, wl(-0.7652) wr(0.7652) seed(50) ci(0.05 -20(0.10)20) d(7.414)
prri ex12_6
prci ex12_6

* rdrandinf on one covariate (not reported)
rdrandinf presdemvoteshlag1 X, wl(-0.7652) wr(0.7652) seed(50)
prri ex12_6_cov

* Table 2  Falsification: every covariate in the selected window
local window = 0.7652
foreach y of global covs {
    ttest `y' if abs(X) <= `window', by(T)
    psc sec12_2_tab_`y'_t r(t)
    rdrandinf `y' X, wl(-`window') wr(`window') seed(50)
    prri sec12_2_tab_`y'
}

* Density test with rdwinselect, binomial test by hand (not reported)
rdwinselect X, wmin(0.7652) nwindows(1)
prws ex12_6_dens
bitesti 41 25 1/2
psc ex12_6_bin r(p)

* Placebo cutoff at 1 (not reported)
rdrandinf Y X, c(1) wl(0.2348) wr(1.7652) seed(50)
prri ex12_6_pl1

* Table 3  Placebo cutoffs -1 and 1
local window = 0.7652
foreach c in -1 1 {
    local nm = cond(`c' < 0, "m1", "1")
    sum Y if X < `c' & X >= `c' - `window'
    psc sec12_3_tab_c`nm'_ml r(mean)
    sum Y if X >= `c' & X < `c' + `window'
    psc sec12_3_tab_c`nm'_mr r(mean)
    rdrandinf Y X, c(`c') wl(`=`c' - `window'') wr(`=`c' + `window'') seed(50)
    prri sec12_3_tab_c`nm'
}

* Snippet 7  Sensitivity: a smaller window
rdrandinf Y X, wl(-0.6934) wr(0.6934) seed(50)
prri ex12_7
parity_close
