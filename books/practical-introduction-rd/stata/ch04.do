* Foundations (2020), Section 4: the continuity-based approach -- Stata
* reference run of CIT_2020_CUP_polecon.do (Meyersson 2014).
clear all
do cit_setup.do
parity_open ch04
use "$cit/CIT_2020_CUP_polecon.dta", clear

* Snippet 8  Two regressions
reg Y X if X < 0 & X >= -20
pex ex4_8_left
local left = _b[_cons]
reg Y X if X >= 0 & X <= 20
pex ex4_8_right
psc ex4_8 _b[_cons] - `left'

* Snippet 9  One regression
gen T_X = X * T
reg Y X T T_X if X >= -20 & X <= 20
pex ex4_9

* Snippets 10-11  Triangular weights, two weighted regressions
gen weights = .
replace weights = (1 - abs(X / 20)) if X < 0 & X >= -20
replace weights = (1 - abs(X / 20)) if X >= 0 & X <= 20
reg Y X [aw = weights] if X < 0 & X >= -20
pex ex4_11_left
local left = _b[_cons]
reg Y X [aw = weights] if X >= 0 & X <= 20
pex ex4_11_right
psc ex4_11 _b[_cons] - `left'

* Snippets 12-14  rdrobust with a fixed bandwidth h = 20
rdrobust Y X, kernel(uniform) p(1) h(20)
prd ex4_12
rdrobust Y X, kernel(triangular) p(1) h(20)
prd ex4_13
rdrobust Y X, kernel(triangular) p(2) h(20)
prd ex4_14

* Snippets 15-16  rdbwselect
rdbwselect Y X, kernel(triangular) p(1) bwselect(mserd)
prbw ex4_15 mserd
rdbwselect Y X, kernel(triangular) p(1) bwselect(msetwo)
prbw ex4_16 msetwo

* Snippets 17-18, 21  rdrobust with the MSE-optimal bandwidth (default)
rdrobust Y X, kernel(triangular) p(1) bwselect(mserd)
prd ex4_17
rdrobust Y X
prd ex4_18

* Snippet 19 (Figure 15)  The rdplot of the local linear fit
rdrobust Y X, p(1) kernel(triangular) bwselect(mserd)
local bandwidth = e(h_l)
rdplot Y X if abs(X) <= `bandwidth', p(1) h(`bandwidth') kernel(triangular) hide
prplot ex4_19

* Snippet 20  No regularization term
rdrobust Y X, kernel(triangular) p(1) bwselect(mserd) scaleregul(0)
prd ex4_20

* Snippet 22  all
rdrobust Y X, kernel(triangular) p(1) bwselect(mserd) all
prd ex4_22

* Snippet 23  CER-optimal bandwidth
rdrobust Y X, kernel(triangular) p(1) bwselect(cerrd)
prd ex4_23

* Snippet 24  All the bandwidths
rdbwselect Y X, kernel(triangular) p(1) all
prbw ex4_24 mserd msetwo msesum msecomb1 msecomb2 cerrd certwo cersum cercomb1 cercomb2

* Snippets 25-26  Covariates
global covariates "vshr_islam1994 partycount lpop1994 merkezi merkezp subbuyuk buyuk"
rdbwselect Y X, covs($covariates) p(1) kernel(triangular) bwselect(mserd) scaleregul(1)
prbw ex4_25 mserd
rdrobust Y X, covs($covariates) p(1) kernel(triangular) bwselect(mserd) scaleregul(1)
prd ex4_26

* Snippets 27-28  Clusters (rdrobust 11 runs vce(nncluster) as vce(cr1))
rdrobust Y X, p(1) kernel(triangular) bwselect(mserd) scaleregul(1) vce(nncluster prov_num)
prd ex4_27
rdrobust Y X, covs($covariates) p(1) kernel(triangular) bwselect(mserd) ///
    scaleregul(1) vce(nncluster prov_num)
prd ex4_28
parity_close
