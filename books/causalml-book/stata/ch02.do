* Chernozhukov et al., Applied Causal Inference Powered by ML and AI --
* module PM2 (ch02.do). Run ch02_penalized_regression.py first: it writes the
* simulated data, the splits and the designs to $sim.
*
* The rigorous lasso is lassopack's rlasso: post=False in the script is
* "rlasso, robust lassopsi" with "predict, xb lasso"; post=True is
* "rlasso, robust" with "predict, xb ols".
clear all
do cml_setup.do
parity_open ch02

capture program drop r2of
program define r2of, rclass
    * r2of <y> <yhat> <if>: 1 - SSE/SST around the mean of the sample
    tempvar e
    quietly gen double `e' = (`1' - `2')^2 `3'
    quietly summarize `e'
    local sse = r(sum)
    quietly summarize `1' `3'
    return scalar r2 = 1 - `sse'/(r(Var)*(r(N)-1))
end

* 2.1 penalized regressions on simulated data: test-sample R2
foreach reg in sparse dense sparsedense {
    import delimited using "$sim/ch02_pen_`reg'.csv", clear asdouble
    quietly rlasso y x* if test == 0, robust lassopsi
    quietly predict double p1, xb lasso
    r2of y p1 "if test == 1"
    local a = r(r2)
    quietly rlasso y x* if test == 0, robust
    quietly predict double p2, xb ols
    r2of y p2 "if test == 1"
    pnum sec2_1_`reg' rlasso `a' rlasso_post r(r2)
}

* 2.2 wage prediction
import delimited using "$sim/ch02_wage_split.csv", clear
gen long row = _n
tempfile split
save `split'
import delimited using "$sim/ch02_wage_design.csv", clear asdouble
gen long row = _n
merge 1:1 row using `split', nogenerate
quietly regress y b* if test == 0
quietly predict double pb if test == 1
r2of y pb "if test == 1"
psc sec2_2_base_test r(r2)

capture program drop cvr2
program define cvr2
    * cvr2 <id> <method> <varlist>: R2 of each held-out fold and their mean
    gettoken id 0 : 0
    gettoken method 0 : 0
    local args
    local s = 0
    forvalues k = 1/5 {
        capture drop ph
        if "`method'" == "ols" {
            quietly regress y `0' if fold != `k'
            quietly predict double ph if fold == `k'
        }
        else if "`method'" == "mnls" {
            unab X : `0'
            capture drop pm
            mnls fit pm, y(y) x(`X')
            quietly gen double ph = pm if fold == `k'
        }
        else {
            quietly rlasso y `0' if fold != `k', robust
            quietly predict double ph if fold == `k', xb ols
        }
        r2of y ph "if fold == `k'"
        local args `args' fold`k' `=r(r2)'
        local s = `s' + r(r2)
    }
    pnum `id' `args' mean `s'/5
end
cvr2 sec2_2_cv_base ols b*
* f1-f246, not f*: the fold label is a variable too, and "f*" would take it in.
* In folds 3 and 4 a column of the flexible design is collinear in the training
* rows only, so the held-out predictions depend on the least-squares solution:
* the notebook's learner takes the minimum-norm one (mnls.ado). regress drops
* columns instead: "cvr2 sec2_2_cv_flex ols f1-f246" (fold 3: R2 0.115, not 0.210).
cvr2 sec2_2_cv_flex mnls f1-f246
cvr2 sec2_2_cv_rlasso rlasso f1-f246

* 2.3 heterogeneous effects: partialling out each of columns 980-991
import delimited using "$sim/ch02_het_design.csv", clear asdouble
unab H : h*
local n = _N
local j = 0
forvalues t = 980/991 {
    local ++j
    local ht h`t'
    local W : list H - ht
    quietly rlasso y `W', robust lassopsi
    quietly predict double ry, resid lasso
    quietly rlasso h`t' `W', robust lassopsi
    quietly predict double rd`j', resid lasso
    quietly gen double num = ry*rd`j'
    quietly gen double den = rd`j'^2
    quietly summarize num
    local s1 = r(sum)
    quietly summarize den
    local a`j' = `s1'/r(sum)
    local J`j' = r(mean)
    quietly gen double e`j' = ry - `a`j''*rd`j'
    quietly gen double s2 = (rd`j'*e`j')^2
    quietly summarize s2
    local se`j' = sqrt(r(mean)/`J`j''^2/`n')
    drop ry num den s2
}
forvalues j = 1/12 {
    file write pfile "sec2_3_effects,t`j'," %21.0g (`a`j'') "," %21.0g (`se`j'') _n
}

* 2.4 convergence hypothesis
import delimited using "$cm/GrowthData.csv", clear asdouble
drop v1
ds outcome intercept gdpsh465, not
local W `r(varlist)'
regress outcome gdpsh465 `W', vce(robust)
matrix T = r(table)
pest sec2_4_ols _b[gdpsh465] _se[gdpsh465] lower T[5,1] upper T[6,1]
quietly rlasso outcome `W', robust lassopsi
quietly predict double ry, resid lasso
quietly rlasso gdpsh465 `W', robust lassopsi
quietly predict double rd, resid lasso
regress ry rd, noconstant vce(robust)
matrix T = r(table)
pest sec2_4_double_lasso _b[rd] _se[rd] lower T[5,1] upper T[6,1]

* 2.5 non-orthogonal vs orthogonal estimation in an experiment
capture program drop twomeans
program define twomeans, rclass
    * difference in means and the notebook's standard error (variances with divisor n)
    quietly summarize y if d == 1
    local m1 = r(mean)
    local v1 = r(Var)*(r(N)-1)/r(N)
    local n1 = r(N)
    quietly summarize y if d == 0
    local m0 = r(mean)
    local v0 = r(Var)*(r(N)-1)/r(N)
    local n0 = r(N)
    local n = `n0' + `n1'
    return scalar b = `m1' - `m0'
    return scalar se = sqrt((`v0'/(`n0'/`n') + `v1'/(`n1'/`n'))/`n')
end
capture program drop plr
program define plr, rclass
    * plr <ry> <rd>: partialling-out estimate and the notebook's (HC0) standard error
    tempvar a b c
    quietly gen double `a' = `1'*`2'
    quietly gen double `b' = `2'^2
    quietly summarize `a'
    local s1 = r(sum)
    quietly summarize `b'
    local th = `s1'/r(sum)
    local J = r(mean)
    local n = r(N)
    quietly gen double `c' = ((`1' - `th'*`2')*`2')^2
    quietly summarize `c'
    return scalar b = `th'
    return scalar se = sqrt(r(mean)/`J'^2/`n')
end
capture program drop dlasso
program define dlasso, rclass
    * dlasso <varlist W>: double lasso of y on d with controls W
    capture drop ry rd
    quietly rlasso y `0', robust lassopsi
    quietly predict double ry, resid lasso
    quietly rlasso d `0', robust lassopsi
    quietly predict double rd, resid lasso
    plr ry rd
    return add
end

import delimited using "$sim/ch02_rct_one.csv", clear asdouble
twomeans
pest sec2_5_twomeans r(b) r(se)
forvalues j = 1/100 {
    quietly gen double dx`j' = d*x`j'
}
dlasso dx* x*
pest sec2_5_double_lasso r(b) r(se)

capture program drop simsum
program define simsum
    * simsum <id> <hat> [<se>]: mean, sd (divisor R), coverage of 1, mean se
    quietly summarize `2'
    local args mean `r(mean)' sd `=r(sd)*sqrt((r(N)-1)/r(N))'
    if "`3'" != "" {
        tempvar c
        quietly gen double `c' = (`2' - 1.96*`3' <= 1) & (1 <= `2' + 1.96*`3')
        quietly summarize `c'
        local args `args' cover `r(mean)'
        quietly summarize `3'
        local args `args' mean_se `r(mean)'
    }
    pnum `1' `args'
end

import delimited using "$sim/ch02_rct_twomeans.csv", clear asdouble
tempname pf
tempfile tm
postfile `pf' double(b se) using `tm'
forvalues r = 1/100 {
    preserve
    quietly keep if rep == `r'
    twomeans
    post `pf' (r(b)) (r(se))
    restore
}
postclose `pf'
use `tm', clear
simsum sec2_5_sim_twomeans b se

capture program drop reps
program define reps
    * reps <file> <demean>: double lasso, lasso coefficient of d, post-lasso OLS
    args file demean
    import delimited using "$sim/`file'.csv", clear asdouble
    tempname pf
    tempfile out
    postfile `pf' double(dl dlse lassod nv nvse) using `out'
    forvalues r = 1/100 {
        preserve
        quietly keep if rep == `r'
        dlasso x*
        local dl = r(b)
        local dlse = r(se)
        quietly rlasso y d x*, robust lassopsi
        matrix B = e(beta)
        local cn : colnames B
        local pos : list posof "d" in cn
        local ld = cond(`pos' > 0, B[1, max(`pos', 1)], 0)
        local sel `e(selected)'
        local dname d
        local sel : list sel - dname
        if "`demean'" == "1" {
            quietly summarize d
            quietly replace d = d - r(mean)
        }
        capture drop ry rd
        quietly regress y `sel'
        quietly predict double ry, resid
        quietly regress d `sel'
        quietly predict double rd, resid
        plr ry rd
        post `pf' (`dl') (`dlse') (`ld') (r(b)) (r(se))
        restore
    }
    postclose `pf'
    use `out', clear
end
reps ch02_rct_reps 1
simsum sec2_5_sim_double_lasso dl dlse
simsum sec2_5_sim_lasso_d lassod
simsum sec2_5_sim_post_lasso nv nvse
reps ch02_corr_reps 0
simsum sec2_5_corr_post_lasso nv nvse
simsum sec2_5_corr_double_lasso dl dlse

* 2.6 naive vs orthogonal (100 replications)
import delimited using "$sim/ch02_orth_reps.csv", clear asdouble
tempname pf
tempfile orth
postfile `pf' double(naive orth) using `orth'
forvalues r = 1/100 {
    preserve
    quietly keep if rep == `r'
    quietly rlasso y d x*, robust
    local sel `e(selected)'
    local dname d
    local sel : list sel - dname
    quietly regress y d `sel'
    local nv = _b[d] - 1
    quietly rlasso y x*, robust
    quietly predict double ry, resid ols
    quietly rlasso d x*, robust
    quietly predict double rd, resid ols
    quietly regress ry rd
    post `pf' (`nv') (_b[rd] - 1)
    restore
}
postclose `pf'
use `orth', clear
quietly summarize naive
local a1 = r(mean)
local a2 = r(sd)*sqrt((r(N)-1)/r(N))
quietly summarize orth
pnum sec2_6_bias naive_mean `a1' naive_sd `a2' orth_mean `r(mean)' orth_sd `=r(sd)*sqrt((r(N)-1)/r(N))'

parity_close
