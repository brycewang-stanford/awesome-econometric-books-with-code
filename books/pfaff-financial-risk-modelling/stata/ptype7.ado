*! ptype7.ado -- quantiles of type 7 (R's default, numpy's "linear") into r(q)
* ptype7 <var> <probability> [if]
program define ptype7, rclass
    syntax varname [if], p(real)
    marksample touse
    mata: st_numscalar("r(q)", _type7(st_data(., "`varlist'", "`touse'"), `p'))
    return scalar q = r(q)
end
mata:
real scalar _type7(real colvector x, real scalar p)
{
    real colvector s
    real scalar n, h, lo
    s = sort(x, 1)
    n = rows(s)
    h = (n - 1) * p + 1
    lo = floor(h)
    if (lo >= n) return(s[n])
    return(s[lo] + (h - lo) * (s[lo + 1] - s[lo]))
}
end
