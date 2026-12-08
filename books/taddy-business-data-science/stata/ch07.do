* Taddy, Business Data Science (2019), Chapter 7 -- Stata reference run.
* protein.R (k-means, PCA), rollcall_votes.R (PCA), nbc.R (PCR, lasso),
* gas.R (marginal regression, PCR), wine.R (k-means, lasso on the clusters).
* Run ch07_factorization.py first: it writes the starting rows, folds,
* designs and penalty paths to $bds/csv.
version 18
clear all
set more off
set maxvar 5000
adopath + "../../../tools/stata"
adopath + "."
if "$bds" == "" global bds "~/.cache/bds-data"
parity_open ch07

capture program drop kmfit
program define kmfit
    * kmfit <id> <k> <startfile>, vars(varlist): k-means from the rows listed
    * in $bds/csv/<startfile>.csv (put first, then start(firstk)); exports
    * the total within-group sum of squares, group sizes and centres
    * (id "-": nothing exported; $km_within holds the within-group SS)
    syntax anything, vars(varlist)
    tokenize `anything'
    local id `1'
    local k `2'
    tempname fr
    frame create `fr'
    frame `fr': import delimited using "$bds/csv/`3'.csv", clear
    forvalues j = 1/`k' {
        frame `fr': local r`j' = row[`j']
    }
    frame drop `fr'
    tempvar ord key g m w
    gen long `ord' = _n
    gen double `key' = _n + 1e9
    forvalues j = 1/`k' {
        quietly replace `key' = `j' in `r`j''
    }
    sort `key'
    cluster kmeans `vars', k(`k') start(firstk) generate(`g')
    sort `ord'
    quietly gen double `w' = 0
    local args
    local c 0
    foreach v of local vars {
        local ++c
        quietly bysort `g': egen double `m' = mean(`v')
        quietly replace `w' = `w' + (`v' - `m')^2
        forvalues j = 1/`k' {
            quietly summarize `m' if `g' == `j', meanonly
            local c`j'_`c' = r(mean)
        }
        drop `m'
    }
    sort `ord'
    quietly summarize `w'
    global km_within = r(sum)
    local args tot_withinss `r(sum)'
    forvalues j = 1/`k' {
        quietly count if `g' == `j'
        local args `args' n`j' `r(N)'
    }
    forvalues j = 1/`k' {
        local c 0
        foreach v of local vars {
            local ++c
            local args `args' c`j'_`v' `c`j'_`c''
        }
    }
    if "`id'" != "-" pnum `id' `args'
end

* 7.1 protein: scaled, k-means with 3 and 7 groups
import delimited using "$bds/csv/protein.csv", clear asdouble case(preserve) varnames(1)
local foods RedMeat WhiteMeat Eggs Milk Fish Cereals Starch Nuts FrVeg
foreach v of local foods {
    egen double z_`v' = std(`v')
    drop `v'
    rename z_`v' `v'
}
kmfit sec7_1_k3 3 protein_start3, vars(`foods')
kmfit sec7_1_k7 7 protein_start7, vars(`foods')
import delimited using "$bds/csv/protein.csv", clear asdouble case(preserve) varnames(1)

* 7.2 PCA of the correlation matrix, France's scores
pca `foods'
matrix Ev = e(Ev)
local args
forvalues j = 1/9 {
    local args `args' ev`j' `=Ev[1,`j']'
}
pnum sec7_2_eigen `args'
matrix L = e(L)
local args
forvalues j = 1/2 {
    local i 0
    foreach v of local foods {
        local ++i
        local args `args' pc`j'_`v' `=L[`i',`j']'
    }
}
pnum sec7_2_rotation `args'
predict double pc1-pc9, score
local args
forvalues j = 1/9 {
    quietly summarize pc`j' if country == "France", meanonly
    local args `args' pc`j' `r(mean)'
}
pnum sec7_2_france `args'

* 7.2 roll-call votes
* the rows carry the member's name in an unnamed first column
import delimited using "$bds/rollcall-votes.csv", clear asdouble varnames(1)
rename * v#, addnumber
drop v1
pca v*, components(5)
matrix Ev = e(Ev)
local args
forvalues j = 1/5 {
    local args `args' ev`j' `=Ev[1,`j']'
}
pnum sec7_2_votes_eigen `args'
predict double p1, score
sort p1
local args
forvalues j = 1/5 {
    local args `args' low`j' `=p1[`j']'
}
forvalues j = 1/5 {
    local args `args' high`j' `=p1[_N - `j' + 1]'
}
pnum sec7_2_votes_pc1 `args'

* 7.3 NBC pilots: PCA of the average survey answers, PCR, information criteria
import delimited using "$bds/csv/nbc_pcr.csv", clear asdouble case(preserve)
drop PC*
pca q1-q20
predict double PC1-PC20, score
regress PE PC1 PC2
pex sec7_3_pcr
local args
forvalues K = 1/20 {
    quietly regress PE PC1-PC`K'
    local d = `K' + 2
    local n = e(N)
    local args `args' aicc`K' `=-2*e(ll) + 2*`d'*`n'/(`n' - `d' - 1)' bic`K' `=-2*e(ll) + ln(`n')*`d''
}
pnum sec7_3_ic `args'
* lasso on the PCs, on the answers, on both (20-fold CV, 1se)
foreach m in pcr x both {
    preserve
    import delimited using "$bds/csv/nbc_lambda_`m'.csv", clear asdouble
    mkmat lambda, matrix(L`m')
    restore
}
foreach m in pcr x both {
    if "`m'" == "pcr" local xs PC1-PC20
    if "`m'" == "x" local xs q1-q20
    if "`m'" == "both" local xs q1-q20 PC1-PC20
    cvlam PE `xs', lambda(L`m') fold(fold)
    local i1se = r(i1se)
    local lmin = r(lmin)
    local cvmin = r(cvmin)
    local l1se = r(l1se)
    local cv1se = r(cv1se)
    if "`m'" != "both" {
        lampath PE `xs', lambda(L`m')
        lamnz, row(`i1se')
        pnum sec7_3_lasso_`m' lambda_min `lmin' cvm_min `cvmin' lambda_1se `l1se' cvm_sel `cv1se' nzero_sel r(nz)
    }
    else pnum sec7_3_lasso_`m' lambda_min `lmin' cvm_min `cvmin' lambda_1se `l1se' cvm_sel `cv1se'
}

* 7.4 gasoline: marginal regression factor, PCR
import delimited using "$bds/csv/gas.csv", clear asdouble case(preserve)
drop v
gen double v = 0
foreach x of varlist n* {
    quietly correlate `x' octane
    local rho = r(rho)
    quietly summarize `x'
    quietly replace v = v + `x' * `rho' / r(sd)
}
regress octane v
pex sec7_4_mr
* the lasso on the 401 wavelengths is shown in the Python script only:
* coordinate descent does not converge on them at a tight tolerance
pca n*, components(10)
predict double PC1-PC10, score
regress octane PC1-PC10
pex sec7_4_pcr
local args
forvalues K = 5/8 {
    quietly regress octane PC1-PC`K'
    local args `args' bic`K' `=-2*e(ll) + ln(e(N))*(`K' + 2)'
}
pnum sec7_4_bic `args'

* 7.1 wine: k-means with 2 and 30 groups, lasso on clusters and on x^3
import delimited using "$bds/wine.csv", clear asdouble
local chem fixedacidity volatileacidity citricacid residualsugar chlorides freesulfurdioxide totalsulfurdioxide density ph sulphates alcohol
local j 0
foreach v of local chem {
    local ++j
    egen double x`j' = std(`v')
}
kmfit sec7_1_wine2 2 wine_start2, vars(x1-x11)
kmfit - 30 wine_start30, vars(x1-x11)
* the 30-group fit is exported as two numbers only
tempname tss
scalar `tss' = 0
forvalues j = 1/11 {
    quietly summarize x`j'
    scalar `tss' = `tss' + r(Var) * (r(N) - 1)
}
file write pfile "sec7_1_wine30,tot_withinss," %21.0g ($km_within) ",0" _n
file write pfile "sec7_1_wine30,r2," %21.0g (1 - $km_within / `tss') ",0" _n

import delimited using "$bds/csv/wine_lambda_clust.csv", clear asdouble
mkmat lambda, matrix(Wclust)
import delimited using "$bds/csv/wine_design.csv", clear asdouble case(preserve)
cvlam quality k2-k30 white, lambda(Wclust) fold(fold)
local imin = r(imin)
local lmin = r(lmin)
local cvmin = r(cvmin)
local l1se = r(l1se)
matrix C = r(cvm)
local r2 = 1 - `cvmin' / C[1,1]
lampath quality k2-k30 white, lambda(Wclust)
lamnz, row(`imin')
pnum sec7_1_wine_clustreg lambda_min `lmin' cvm_min `cvmin' lambda_1se `l1se' cvm_sel `cvmin' nzero_sel r(nz) oos_r2 `r2'
* the lasso on the 298 raw interactions is shown in the Python script only:
* coordinate descent does not converge on that design at a tight tolerance

parity_close
