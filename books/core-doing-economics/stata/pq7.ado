*! pq7.ado -- R's default quantile (type 7): linear interpolation between
* order statistics. pq7 <var> <p> [if]; returns r(q). Missing values are dropped.
program define pq7, rclass
    gettoken var 0 : 0
    gettoken p 0 : 0
    syntax [if]
    marksample touse, novarlist
    tempname q
    mata: st_numscalar("`q'", _pq7(st_data(., "`var'", "`touse'"), `p'))
    return scalar q = `q'
end

mata:
real scalar _pq7(real colvector x, real scalar p)
{
    real scalar n, h, lo
    x = sort(select(x, x :< .), 1)
    n = rows(x)
    h = (n - 1)*p
    lo = floor(h)
    if (lo + 1 >= n) return(x[n])
    return(x[lo + 1] + (h - lo)*(x[lo + 2] - x[lo + 1]))
}
end
