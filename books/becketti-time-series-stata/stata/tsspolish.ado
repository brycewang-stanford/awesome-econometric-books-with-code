*! tsspolish: carry on tssmooth's search for the smoothing parameters
*
*   tsspolish varname [if], method(exponential|hwinters|shwinters) start(numlist) [options(string)]
*
* tssmooth's own search stops early: on a grid that narrows a few times for
* one parameter, on the logit scale, which cannot reach 0 or 1, for two or
* three. From the parameters tssmooth found, this program minimises the sum of
* squared one-step errors of tssmooth's own series (made with parms(), as
* double) by golden sections in one parameter at a time, until no parameter
* moves by more than 1e-9. r(rss) itself is of no use here: tssmooth adds up
* errors stored as float, which hides changes below 1e-8 of the sum.
* r(parms) then goes into parms() of the final tssmooth.
program define tsspolish, rclass
    version 18
    syntax varname [if], Method(string) Start(numlist) [Options(string)]
    local k : word count `start'
    tempname p old best move
    matrix `p' = J(1, `k', .)
    forvalues j = 1/`k' {
        local v : word `j' of `start'
        matrix `p'[1, `j'] = `v'
    }
    local lo0 = cond("`method'" == "exponential", 1e-9, 0)
    local hi0 = cond("`method'" == "exponential", 1 - 1e-9, 1)
    local cycles = cond(`k' == 1, 1, 60)
    local done = 0
    forvalues c = 1/`cycles' {
        local done = `c'
        scalar `move' = 0
        forvalues j = 1/`k' {
            scalar `old' = `p'[1, `j']
            local half = 0.05
            if `c' > 1 local half = max(20*`last`j'', 1e-7)
            local a = max(`lo0', `old' - `half')
            local b = min(`hi0', `old' + `half')
            mata: tsspolish_golden("`varlist'", "`if'", "`method'", "`options'", "`p'", `j', `a', `b')
            local last`j' = abs(`p'[1, `j'] - `old')
            scalar `move' = max(`move', `last`j'')
        }
        if `move' < 1e-9 continue, break
    }
    local out
    forvalues j = 1/`k' {
        local out `out' `=string(`p'[1, `j'], "%14.12f")'
    }
    return local parms `out'
    return scalar cycles = `done'
    forvalues j = 1/`k' {
        return scalar p`j' = `p'[1, `j']
    }
end

version 18
mata:
real scalar tsspolish_rss(string scalar v, string scalar cond, string scalar method,
                          string scalar opt, real rowvector p)
{
    string scalar name
    real scalar rss
    real colvector e
    name = st_tempname()
    stata("quietly tssmooth " + method + " double " + name + " = " + v + " " + cond +
          ", parms(" + invtokens(strofreal(p, "%14.12f")) + ") " + opt)
    e = select(st_data(., v) - st_data(., name), st_data(., v) - st_data(., name) :< .)
    rss = quadcross(e, e)
    stata("drop " + name)
    return(rss)
}
void tsspolish_golden(string scalar v, string scalar cond, string scalar method,
                      string scalar opt, string scalar pname, real scalar j, real scalar a, real scalar b)
{
    real rowvector p
    real scalar g, x1, x2, f1, f2, fa, fb, lo, hi
    p = st_matrix(pname)
    lo = a; hi = b
    p[j] = a; fa = tsspolish_rss(v, cond, method, opt, p)
    p[j] = b; fb = tsspolish_rss(v, cond, method, opt, p)
    g = (sqrt(5) - 1) / 2
    x1 = b - g*(b - a); x2 = a + g*(b - a)
    p[j] = x1; f1 = tsspolish_rss(v, cond, method, opt, p)
    p[j] = x2; f2 = tsspolish_rss(v, cond, method, opt, p)
    while (b - a > 2e-10) {
        if (f1 <= f2) {
            b = x2; x2 = x1; f2 = f1; x1 = b - g*(b - a)
            p[j] = x1; f1 = tsspolish_rss(v, cond, method, opt, p)
        }
        else {
            a = x1; x1 = x2; f1 = f2; x2 = a + g*(b - a)
            p[j] = x2; f2 = tsspolish_rss(v, cond, method, opt, p)
        }
    }
    p[j] = (a + b)/2
    f1 = tsspolish_rss(v, cond, method, opt, p)
    if (fa <= f1 & fa <= fb) p[j] = lo
    else if (fb <= f1) p[j] = hi
    st_matrix(pname, p)
}
end
