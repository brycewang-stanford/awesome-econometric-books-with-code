* Taddy, Business Data Science (2019), Chapter 8 -- Stata reference run.
* text.R: lasso of partisan slant on phrase indicators (congress109), PCA
* and lasso of restaurant ratings on bigram counts (we8there).
* Run ch08_text.py first: it writes the designs, folds and penalty paths
* to $bds/csv.
version 18
clear all
set more off
set maxvar 10000
adopath + "../../../tools/stata"
adopath + "."
if "$bds" == "" global bds "~/.cache/bds-data"
parity_open ch08

* 8.3 congress109: lasso on phrase indicators, 5-fold CV
import delimited using "$bds/csv/congress_lambda.csv", clear asdouble
mkmat lambda, matrix(L)
import delimited using "$bds/csv/congress_lasso.csv", clear asdouble case(preserve)
cvlam repshare p*, lambda(L) fold(fold)
pnum sec8_3_slant lambda_min r(lmin) cvm_min r(cvmin) lambda_1se r(l1se) cvm_sel r(cvmin)

* 8.2 we8there: PCA of the scaled bigram counts, PC1 by overall rating
import delimited using "$bds/csv/we8there_lambda.csv", clear asdouble
mkmat lambda, matrix(L)
import delimited using "$bds/csv/we8there_lasso.csv", clear asdouble case(preserve)
pca t*, components(4)
matrix Ev = e(Ev)
pnum sec8_2_pca_eigen ev1 Ev[1,1] ev2 Ev[1,2] ev3 Ev[1,3] ev4 Ev[1,4]
predict double pc1, score
local args
forvalues r = 1/5 {
    quietly summarize pc1 if stars == `r', meanonly
    local args `args' overall`r' `r(mean)'
}
pnum sec8_2_pca_pc1 `args'
drop pc1

* lasso of the rating on the counts, 5-fold CV
cvlam stars t*, lambda(L) fold(fold)
matrix C = r(cvm)
pnum sec8_2_words lambda_min r(lmin) cvm_min r(cvmin) lambda_1se r(l1se) cvm_sel r(cvmin) oos_r2 1-r(cvmin)/C[1,1]

parity_close
