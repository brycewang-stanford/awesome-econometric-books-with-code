* Gaillac and L'Hour, Chapter 4 -- density of the post-selection estimator
* (Leeb and Potscher), Figures 4.1 and 4.2: closed form on a grid.
clear
do gl_setup.do
parity_open ch04

set obs 60
gen double x = -3 + .1*(_n - 1)
local n 100
local c = sqrt(ln(`n'))
foreach rho in .4 .7 .9 {
    local vars
    local k 0
    foreach beta in .5 .3 .2 .1 {
        local ++k
        local s = sqrt(`n')*`beta'
        local pr = normal(`s' + `c') - normal(`s' - `c')
        local r = sqrt(1 - `rho'^2)
        gen double f`k' = `pr'*normalden(x, -`rho'*`s', `r') ///
            + (1 - (normal((`s' + `rho'*x)/`r' + `c'/`r') - normal((`s' + `rho'*x)/`r' - `c'/`r')))*normalden(x)
        local vars `vars' f`k'
    }
    mkmat `vars', matrix(F)
    matrix F = vec(F)'
    local tag = cond(`rho' == .4, "ex4_1_rho04", cond(`rho' == .7, "ex4_2_rho07", "ex4_2_rho09"))
    pmat `tag' F
    drop f*
}

parity_close
