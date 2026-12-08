*! pchain.ado -- mean, sd and type-7 quantiles (R/coda) of one chain
* pchain <id> <var> [if]: writes mean, sd, q025, q50, q975 as one example
program define pchain
    syntax anything(name=args) [if]
    gettoken id v : args
    local v = strtrim("`v'")
    marksample touse, novarlist
    quietly summarize `v' if `touse'
    local m = r(mean)
    local s = r(sd)
    mata: _pchain_q("`v'", "`touse'")
    file write pfile "`id',mean," %21.0g (`m') ",0" _n
    file write pfile "`id',sd," %21.0g (`s') ",0" _n
    file write pfile "`id',q025," %21.0g (`q025') ",0" _n
    file write pfile "`id',q50," %21.0g (`q50') ",0" _n
    file write pfile "`id',q975," %21.0g (`q975') ",0" _n
end
mata:
void _pchain_q(string scalar v, string scalar touse)
{
    real colvector x
    real rowvector p
    real scalar i, n, h, lo
    x = sort(st_data(., v, touse), 1)
    n = rows(x)
    p = (0.025, 0.5, 0.975)
    for (i = 1; i <= 3; i++) {
        h = (n - 1) * p[i] + 1
        lo = floor(h)
        st_local("q" + ("025", "50", "975")[i], strofreal(lo >= n ? x[n] : x[lo] + (h - lo) * (x[lo + 1] - x[lo]), "%21.0g"))
    }
}
end
