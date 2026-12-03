*! pq7.ado -- R's default quantile (type 7): linear interpolation between
* order statistics. pq7 <var> <p>; returns r(q). Missing values are dropped.
program define pq7, rclass
    args var p
    tempname q
    mata: st_numscalar("`q'", _pq7(st_data(., "`var'"), `p'))
    return scalar q = `q'
end

mata:
real scalar _pq7(real colvector x, real scalar p)
{
    real scalar n, h, lo
    x = sort(select(x, x :< .), 1)
    n = rows(x)
    h = (n - 1)*p + 1
    lo = floor(h)
    if (lo >= n) return(x[n])
    return(x[lo] + (h - lo)*(x[lo + 1] - x[lo]))
}
end
