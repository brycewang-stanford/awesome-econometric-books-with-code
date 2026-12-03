* Section 5.4: naive post-selection, double selection, double selection with
* cross-fitting, on the 20 draws written by ch05_methodology.py.
* The lasso min (1/n) SSR + alpha sum|b| is lasso2 ..., lambda(n*alpha) unitloadings.
* tolzero(1e-10): lasso2 rounds coefficients below 1e-4 to zero by default, which
* drops covariates that the exact minimiser keeps with a coefficient of 1e-5.
import delimited using "$gl/sim/ch05_ds.csv", clear asdouble
local p 300
global X x1-x300
local nsim 20
matrix EST = J(`nsim', 3, .)
matrix STD = J(`nsim', 3, .)
matrix SEL = J(1, 2, .)

capture program drop lsel
program define lsel, rclass
    * lsel <depvar> <if-condition> <alpha> [notpen]: selected covariates
    args v cond a np
    quietly count if `cond'
    local n = r(N)
    if "`np'" == "" quietly lasso2 `v' $X if `cond', lambda(`=`n'*`a'') unitloadings tolzero(1e-10)
    else quietly lasso2 `v' d $X if `cond', lambda(`=`n'*`a'') unitloadings notpen(d) tolzero(1e-10)
    local s `e(selected)'
    local s : list s - np
    return local sel `s'
end

capture program drop dsel
program define dsel, rclass
    args cond a
    lsel d "`cond'" `a'
    local sd `r(sel)'
    lsel y "`cond'" `a'
    local sy `r(sel)'
    local s : list sd | sy
    return local sel `s'
    local k : word count `s'
    return scalar k = `k'
end

forvalues r = 1/`nsim' {
    local n 200
    local g = .1/ln(max(`n', `p'))
    local a = 2*1.1*invnormal(1 - .5*`g'/`p')/sqrt(`n')
    * 1. naive post-selection, HC0 standard error
    lsel y "rep == `r'" `a' d
    local s `r(sel)'
    quietly regress y d `s' if rep == `r', vce(robust)
    matrix EST[`r', 1] = _b[d]
    matrix STD[`r', 1] = _se[d]*sqrt((e(N) - e(df_m) - 1)/e(N))
    if `r' == 1 matrix SEL[1, 1] = `: word count `s''
    * 2. double selection
    dsel "rep == `r'" `a'
    local s `r(sel)'
    local k = r(k)
    if `r' == 1 matrix SEL[1, 2] = `k'
    quietly regress y d `s' if rep == `r'
    matrix EST[`r', 2] = _b[d]
    quietly predict double ey if rep == `r', resid
    if `k' > 0 {
        quietly regress d `s' if rep == `r'
        quietly predict double ed if rep == `r', resid
    }
    else {
        quietly summarize d if rep == `r'
        quietly gen double ed = d - r(mean) if rep == `r'
    }
    quietly gen double t1 = (ed*ey)^2
    quietly gen double t2 = ed^2
    quietly summarize t1 if rep == `r'
    local num = r(sum)/(`n' - `k' - 1)
    quietly summarize t2 if rep == `r'
    matrix STD[`r', 2] = sqrt(`num'/(r(sum)/`n')^2)/sqrt(`n')
    drop ey ed t1 t2
    * 3. double selection with cross-fitting
    local num 0
    local den 0
    local tsum 0
    forvalues k = 1/5 {
        quietly count if rep == `r' & fold != `k'
        local nk = r(N)
        local gk = .1/ln(max(`nk', `p'))
        local ak = 1.1*invnormal(1 - .5*`gk'/`p')/sqrt(`nk')
        dsel "rep == `r' & fold != `k'" `ak'
        local s `r(sel)'
        if r(k) > 0 {
            quietly regress y `s' if rep == `r' & fold != `k'
            quietly predict double ey if rep == `r' & fold == `k'
            quietly replace ey = y - ey
            quietly regress d `s' if rep == `r' & fold != `k'
            quietly predict double ed if rep == `r' & fold == `k'
            quietly replace ed = d - ed
        }
        else {
            quietly summarize y if rep == `r' & fold != `k'
            quietly gen double ey = y - r(mean) if rep == `r' & fold == `k'
            quietly summarize d if rep == `r' & fold != `k'
            quietly gen double ed = d - r(mean) if rep == `r' & fold == `k'
        }
        quietly regress ey ed
        local tsum = `tsum' + _b[ed]
        quietly gen double t1 = (ed*ey)^2
        quietly gen double t2 = ed^2
        quietly summarize t1
        local num = `num' + r(sum)
        quietly summarize t2
        local den = `den' + r(sum)
        drop ey ed t1 t2
    }
    matrix EST[`r', 3] = `tsum'/5
    matrix STD[`r', 3] = sqrt((`num'/`n')/(`den'/`n')^2)/sqrt(`n')
    display "replication `r': " EST[`r', 1] " " EST[`r', 2] " " EST[`r', 3]
}

matrix R1 = EST[1, 1...]
matrix S1 = STD[1, 1...]
pmat sec5_4_rep1 R1, se(S1)
pnum sec5_4_rep1_selected naive SEL[1,1] ds SEL[1,2]
pmat sec5_4_estimates EST, se(STD)
mata:
    E = st_matrix("EST"); S = st_matrix("STD")
    T = (mean(E) :- .5) \ sqrt(mean((E :- .5):^2)) \ mean(abs(E :- .5) :< invnormal(.975)*S)
    st_matrix("TAB", T)
end
pmat sec5_4_table TAB
